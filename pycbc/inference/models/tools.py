"""Common utility functions for calculation of likelihoods"""

import logging
from distutils.util import strtobool

import numpy
import numpy.random
import tqdm
from scipy import ndimage
from scipy.interpolate import interp1d
from scipy.special import erfcx, i0e, log_ndtr, logsumexp

from pycbc.constants import C_SI
from pycbc.detector import Detector
from pycbc.distributions import JointDistribution
from pycbc.waveform import FailedWaveformError

logger = logging.getLogger(__name__)

# Earth radius in seconds
EARTH_RADIUS = 0.031


def str_to_tuple(sval, ftype):
    """Convenience parsing to convert str to tuple"""
    if sval is None:
        return ()
    return tuple(ftype(x.strip(" ")) for x in sval.split(","))


def str_to_bool(sval):
    """Ensure value is a bool if it can be converted"""
    if isinstance(sval, str):
        return strtobool(sval)
    return sval


def draw_sample(loglr, size=None, rng=numpy.random):
    """Draw a random index from a 1-d vector with loglr weights"""
    x = rng.uniform(size=size) if size else rng.uniform()
    loglr = loglr - loglr.max()
    cdf = numpy.exp(loglr).cumsum()
    cdf /= cdf[-1]
    return numpy.searchsorted(cdf, x)


def _rows(values):
    """View each row of a 2-d integer array as one value, so that rows can
    be sorted and searched for as a whole"""
    values = numpy.ascontiguousarray(values, dtype=numpy.int64)
    return values.view(numpy.dtype((numpy.void, 8 * values.shape[1]))).ravel()


class DistMarg:
    """Help class to add bookkeeping for likelihood marginalization"""

    def setup_marginalization(
        self,
        variable_params,
        marginalize_phase=False,
        marginalize_distance=False,
        marginalize_distance_param="distance",
        marginalize_distance_samples=int(1e4),
        marginalize_distance_interpolator=False,
        marginalize_distance_snr_range=None,
        marginalize_distance_density=None,
        marginalize_vector_params=None,
        marginalize_vector_samples=1e3,
        marginalize_sky_initial_samples=1e6,
        marginalize_sky_analytic=False,
        monitor_vector_ess=False,
        **kwargs,
    ):
        """
        Setup the model for use with distance marginalization

        This function sets up precalculations for distance / phase
        marginalization. For distance margininalization it modifies the
        model to internally remove distance as a parameter.

        Parameters
        ----------
        variable_params: list of strings
            The set of variable parameters
        marginalize_phase: bool, False
            Do analytic marginalization (appopriate only for 22 mode waveforms)
        marginalize_distance: bool, False
            Marginalize over distance
        marginalize_distance_param: str
            Name of the parameter that is used to determine the distance.
            This might be 'distance' or a parameter which can be converted
            to distance by a provided univariate transformation.
        marginalize_distance_interpolator: bool
            Use a pre-calculated interpolating function for the distance
            marginalized likelihood.
        marginalize_distance_snr_range: tuple of floats, (1, 50)
            The SNR range for the interpolating function to be defined in.
            If a sampler goes outside this range, the logl will be returned
            as -numpy.inf.
        marginalize_distance_density: tuple of intes, (1000, 1000)
            The dimensions of the interpolation grid over (sh, hh).
        marginalize_sky_analytic: bool
            Draw (tc, ra, dec) by inverting the inter-detector delays in closed
            form instead of looking them up in the pregenerated map. The
            physical region is the exact ellipse the delays allow, so a drawn
            delay tuple cannot fail to correspond to a sky position, and the
            prior/proposal ratio is analytic rather than approximate. The
            draw is isotropic and reweighted to the ra and dec priors, so a
            sky prior much narrower than the whole sky wastes most draws.
            Falls back to the map, with a warning, if it cannot produce a
            usable draw.

        Returns
        -------
        variable_params: list of strings
            Set of variable params (missing distance-related parameter).
        kwags: dict
            The keyword arguments to the model initialization, may be modified
            from the original set by this function.

        """

        def pop_prior(param):
            variable_params.remove(param)
            old_prior = kwargs["prior"]

            dists = [d for d in old_prior.distributions if param not in d.params]
            dprior = next(d for d in old_prior.distributions if param in d.params)
            prior = JointDistribution(variable_params, *dists, **old_prior.kwargs)
            kwargs["prior"] = prior
            return dprior

        self.reconstruct_phase = False
        self.reconstruct_distance = False
        self.reconstruct_vector = False
        self.precalc_antenna_factors = False

        # the flag used in `_loglr`
        self.return_sh_hh = False

        # Handle any requested parameter vector / brute force marginalizations
        self.marginalize_vector_params = {}
        self.marginalized_vector_priors = {}
        self.vsamples = int(marginalize_vector_samples)

        # seeded from the global stream so numpy.random.seed still works
        self._draw_seed = numpy.random.randint(0, 2**63)

        self.marginalize_sky_initial_samples = int(
            float(marginalize_sky_initial_samples)
        )
        self.marginalize_sky_analytic = str_to_bool(marginalize_sky_analytic)
        self._sky_detectors = None

        for param in str_to_tuple(marginalize_vector_params, str):
            logger.info(
                "Marginalizing over %s, %s points from prior", param, self.vsamples
            )
            self.marginalized_vector_priors[param] = pop_prior(param)

        # polarization_samples kwarg has been deprecated
        if "polarization_samples" in kwargs:
            raise ValueError(
                "polarization_samples is no longer supported. "
                "Use `marginalize_vector_params` instead."
            )

        self.reset_vector_params()

        self.monitor_vector_ess = str_to_bool(monitor_vector_ess)

        self.marginalize_phase = str_to_bool(marginalize_phase)

        self.distance_marginalization = False
        self.distance_interpolator = None

        marginalize_distance = str_to_bool(marginalize_distance)
        self.marginalize_distance = marginalize_distance
        if not marginalize_distance:
            return variable_params, kwargs

        if isinstance(marginalize_distance_snr_range, str):
            marginalize_distance_snr_range = str_to_tuple(
                marginalize_distance_snr_range, float
            )

        if isinstance(marginalize_distance_density, str):
            marginalize_distance_density = str_to_tuple(
                marginalize_distance_density, int
            )

        logger.info("Marginalizing over distance")

        # Take distance out of the variable params since we'll handle it
        # manually now
        dprior = pop_prior(marginalize_distance_param)

        if len(dprior.params) != 1 or not hasattr(dprior, "bounds"):
            raise ValueError(
                "Distance Marginalization requires a univariate and bounded prior"
            )

        # Set up distance prior vector and samples

        # (1) prior is using distance
        if dprior.params[0] == "distance":
            logger.info(
                "Prior is directly on distance, setting up %s grid weights",
                marginalize_distance_samples,
            )
            dmin, dmax = dprior.bounds["distance"]
            dist_locs = numpy.linspace(dmin, dmax, int(marginalize_distance_samples))
            dist_weights = [dprior.pdf(distance=loc) for loc in dist_locs]
            dist_weights = numpy.array(dist_weights)

        # (2) prior is univariate and can be converted to distance
        elif marginalize_distance_param != "distance":
            waveform_transforms = kwargs["waveform_transforms"]
            pname = dprior.params[0]
            logger.info("Settings up transform,  prior is in terms of %s", pname)
            wtrans = [d for d in waveform_transforms if "distance" not in d.outputs]
            if len(wtrans) == 0:
                wtrans = None
            kwargs["waveform_transforms"] = wtrans
            dtrans = next(d for d in waveform_transforms if "distance" in d.outputs)
            v = dprior.rvs(int(1e8))
            d = dtrans.transform({pname: v[pname]})["distance"]
            d.sort()
            cdf = numpy.arange(1, len(d) + 1) / len(d)
            i = interp1d(d, cdf)
            dmin, dmax = d.min(), d.max()
            logger.info("Distance range %s-%s", dmin, dmax)
            x = numpy.linspace(dmin, dmax, int(marginalize_distance_samples) + 1)
            xl, xr = x[:-1], x[1:]
            dist_locs = 0.5 * (xr + xl)
            dist_weights = i(xr) - i(xl)
        else:
            raise ValueError("No prior seems to determine the distance")

        dist_weights /= dist_weights.sum()
        dist_ref = 0.5 * (dmax + dmin)
        self.dist_locs = dist_locs
        self.distance_marginalization = dist_ref / dist_locs, dist_weights
        self.distance_interpolator = None

        if str_to_bool(marginalize_distance_interpolator):
            setup_args = {}
            if marginalize_distance_snr_range:
                setup_args["snr_range"] = marginalize_distance_snr_range
            if marginalize_distance_density:
                setup_args["density"] = marginalize_distance_density
            i = setup_distance_marg_interpolant(
                self.distance_marginalization,
                phase=self.marginalize_phase,
                **setup_args,
            )
            self.distance_interpolator = i

        kwargs["static_params"]["distance"] = dist_ref

        # Save marginalized parameters' name into one place,
        # coa_phase will be a static param if been marginalized
        if marginalize_distance:
            self.marginalized_params_name = [
                *list(self.marginalize_vector_params.keys()),
                marginalize_distance_param,
            ]

        return variable_params, kwargs

    @property
    def tc_ref_frame(self):
        """The frame in which tc is sampled ('geocentric' or a detector)"""
        static = getattr(self, "static_params", None) or {}
        return static.get("tc_ref_frame", "geocentric")

    def geocentric_tc(self, tc, ra, dec):
        """Convert tc from the frame it is sampled in to geocentric time"""
        refframe = self.tc_ref_frame
        if refframe == "geocentric":
            return tc
        refdet = getattr(self, "_tc_ref_det", None)
        if refdet is None or refdet.name != refframe:
            refdet = self._tc_ref_det = Detector(refframe)
        return tc - refdet.time_delay_from_earth_center(ra, dec, tc)

    @property
    def tc_window_padding(self):
        """
        Maximum time offset between the tc reference frame and any
        detector, used to pad the tc prior when searching SNR time series
        """
        if self.tc_ref_frame == "geocentric":
            return EARTH_RADIUS
        # From one detector to another can be up to an Earth diameter
        return 2.0 * EARTH_RADIUS

    def reset_vector_params(self):
        """Redraw vector params from their priors"""
        for param in self.marginalized_vector_priors:
            vprior = self.marginalized_vector_priors[param]
            values = vprior.rvs(self.vsamples)[param]
            self.marginalize_vector_params[param] = values
        self._prior_vector_draws = dict(self.marginalize_vector_params)

    @property
    def draw_seed(self):
        """
        The seed of the draws made for the marginalization at each point

        The draws are fixed by this seed and the point, so a point always
        gives the same likelihood. Its scatter over seeds is the random
        error of the marginalization::

            for seed in range(20):
                model.draw_seed = seed
                model.update(**point)
                loglrs.append(model.loglr)

        Call ``update`` after setting it, as above. The sky map is drawn from
        the seed too, so it is made again. Setting the first seed again gives
        the first likelihood again. Parameters drawn from their prior keep
        their values; :py:meth:`reset_vector_params` redraws those.
        """
        return self._draw_seed

    @draw_seed.setter
    def draw_seed(self, seed):
        if hasattr(self, "premarg"):
            raise ValueError(
                "draw_seed cannot be changed when the marginalization points "
                "are precalculated, as they were drawn with the old one"
            )
        self._draw_seed = seed
        # where the sky map is kept
        if hasattr(self, "tinfo"):
            del self.tinfo

    def _point_rng(self, stream=0):
        """A generator seeded by the draw seed and the current point

        Generators made at the same point with a different ``stream`` give
        draws independent of each other.
        """
        seed = [self._draw_seed]
        if self._current_params is not None:
            params = self._current_params
            values = [params.get(p, numpy.nan) for p in self.variable_params]
            seed += list(numpy.array(values, dtype=float).view(numpy.uint32))
        spawn_key = (stream,) if stream else ()
        return numpy.random.default_rng(
            numpy.random.SeedSequence(seed, spawn_key=spawn_key)
        )

    def _use_prior_draws(self, size):
        """Use the prior draws, for a point whose SNR-based draws failed"""
        for param in ("tc", "ra", "dec"):
            if param in self._prior_vector_draws:
                self.marginalize_vector_params[param] = self._prior_vector_draws[param]
        self.marginalize_vector_params["logw_partial"] = numpy.zeros(size)
        self.precalc_antenna_factors = False
        if self._current_params is not None:
            self._current_params.update(self.marginalize_vector_params)

    def marginalize_loglr(
        self, sh_total, hh_total, skip_vector=False, return_peak=False
    ):
        """
        Return the marginal likelihood

        Parameters
        ----------
        sh_total: float or ndarray
            The total <s|h> inner product summed over detectors
        hh_total: float or ndarray
            The total <h|h> inner product summed over detectors
        skip_vector: bool, False
            If true, and input is a vector, do not marginalize over that
            vector, instead return the likelihood values as a vector.

        """
        interpolator = self.distance_interpolator
        return_complex = False
        distance = self.distance_marginalization

        if self.reconstruct_vector:
            skip_vector = True

        if self.reconstruct_distance:
            interpolator = None
            skip_vector = True

        if self.reconstruct_phase:
            interpolator = None
            distance = False
            skip_vector = True
            return_complex = True

        return marginalize_likelihood(
            sh_total,
            hh_total,
            logw=self.marginalize_vector_weights,
            phase=self.marginalize_phase,
            interpolator=interpolator,
            distance=distance,
            skip_vector=skip_vector,
            return_complex=return_complex,
            return_peak=return_peak,
            monitor_ess=self.monitor_vector_ess,
        )

    def get_sh_hh(self):
        """
        Return the inner products at the current point

        With a vector marginalization they are arrays, with a value for each
        of the draws that ``loglr`` is made from. The log weights of those
        draws are in ``marginalize_vector_weights``, and
        ``marginalize_loglr(sh, hh, skip_vector=True)`` gives the likelihood
        of each. The model is left as reading ``loglr`` leaves it.

        Returns
        -------
        sh_total: complex or ndarray
            The total <s|h> inner product summed over detectors
        hh_total: float or ndarray
            The total <h|h> inner product summed over detectors

        """
        # sets the point up, and is then what later reads of it return
        _ = self.loglr
        # the same draws are made again, and would add to the weights again
        weights = self.marginalize_vector_weights
        self.marginalize_vector_weights = -numpy.log(self.vsamples)
        self.return_sh_hh = True
        try:
            products = self._loglr()
        finally:
            self.return_sh_hh = False
            self.marginalize_vector_weights = weights

        # without a waveform a model gives -inf, for both or in their place
        hh_total = products[1] if isinstance(products, tuple) else products
        if numpy.any(hh_total == -numpy.inf):
            raise FailedWaveformError("There is no waveform at the current point")
        return products

    def premarg_draw(self):
        """Choose random samples from prechosen set"""
        # Update the current proposed times and the marginalization values
        logw = self.premarg["logw_partial"]
        if self.vsamples == len(logw):
            choice = slice(None, None)
        else:
            choice = self._point_rng().choice(
                len(logw), size=self.vsamples, replace=False
            )

        for k in self.snr_params:
            self.marginalize_vector_params[k] = self.premarg[k][choice]

        self._current_params.update(self.marginalize_vector_params)
        self.sample_idx = self.premarg["sample_idx"][choice]

        # Update the importance weights for each vector sample. They are
        # not renormalized to sum to one: that would make the integral over
        # the marginalized parameters an average over them instead.
        self.marginalize_vector_weights = self.marginalize_vector_weights + logw[choice]
        return self.marginalize_vector_params

    def snr_draw(self, wfs=None, snrs=None, size=None):
        """
        Improve the monte-carlo vector marginalization using the SNR time
        series of each detector
        """
        try:
            p = self.current_params
            set_scalar = numpy.isscalar(p["tc"])
        except (AttributeError, KeyError, TypeError, ValueError):
            set_scalar = False

        if not set_scalar:
            if hasattr(self, "premarg"):
                return self.premarg_draw()

            if snrs is None:
                snrs = self.get_snr(wfs)
            if "tc" in self.marginalized_vector_priors and not (
                "ra" in self.marginalized_vector_priors
                or "dec" in self.marginalized_vector_priors
            ):
                return self.draw_times(snrs, size=size)
            if (
                "tc" in self.marginalized_vector_priors
                and "ra" in self.marginalized_vector_priors
                and "dec" in self.marginalized_vector_priors
            ):
                return self.draw_sky_times(snrs, size=size)
        else:
            # OK, we couldn't do anything with the requested monte-carlo
            # marginalizations.
            self.precalc_antenna_factors = None
            return None
        return None

    def draw_times(self, snrs, size=None):
        """
        Draw times consistent with the incoherent network SNR

        Parameters
        ----------
        snrs: dist of TimeSeries

        """
        if not hasattr(self, "tinfo"):
            # determine the rough time offsets for this sky location
            tcprior = self.marginalized_vector_priors["tc"]
            tcmin, tcmax = tcprior.bounds["tc"]
            tcave = (tcmax + tcmin) / 2.0
            ifos = list(snrs.keys())
            if hasattr(self, "keep_ifos"):
                ifos = self.keep_ifos
            d = {ifo: Detector(ifo, reference_time=tcave) for ifo in ifos}
            self.tinfo = tcmin, tcmax, tcave, ifos, d
            self.snr_params = ["tc"]

        tcmin, tcmax, tcave, ifos, d = self.tinfo
        vsamples = size if size is not None else self.vsamples

        # Determine the weights for the valid time range
        ra = self._current_params["ra"]
        dec = self._current_params["dec"]

        # Determine the common valid time range
        iref = ifos[0]
        dref = d[iref]
        # time delay from the frame tc is sampled in to the reference ifo
        dt = dref.arrival_time(tcave, ra, dec, self.tc_ref_frame) - tcave

        starts = []
        ends = []

        delt = snrs[iref].delta_t
        tmin = tcmin + dt - delt
        tmax = tcmax + dt + delt
        if hasattr(self, "tstart"):
            tmin = self.tstart[iref]
            tmax = self.tend[iref]

        # Make sure we draw from times within prior and that have enough
        # SNR calculated to do later interpolation
        starts.append(max(tmin, snrs[iref].start_time + delt))
        ends.append(min(tmax, snrs[iref].end_time - delt * 2))

        idels = {}
        for ifo in ifos[1:]:
            dti = d[ifo].time_delay_from_detector(dref, ra, dec, tcave)
            idel = round(dti / snrs[iref].delta_t) * snrs[iref].delta_t
            idels[ifo] = idel

            starts.append(snrs[ifo].start_time - idel)
            ends.append(snrs[ifo].end_time - idel)
        start = max(starts)
        end = min(ends)
        if end <= start:
            self._use_prior_draws(vsamples)
            return None

        # get the weights
        snr = snrs[iref].time_slice(start, end, mode="nearest")
        logweight = snr.squared_norm().numpy()
        for ifo in ifos[1:]:
            idel = idels[ifo]
            snrv = snrs[ifo].time_slice(
                snr.start_time + idel, snr.end_time + idel, mode="nearest"
            )
            logweight += snrv.squared_norm().numpy()
        logweight /= 2.0
        logweight -= logsumexp(logweight)  # Normalize to PDF

        # Draw proportional to the incoherent likelihood
        # Draw first which time sample
        rng = self._point_rng()
        tci = draw_sample(logweight, size=vsamples, rng=rng)
        # Second draw a subsample size offset so that all times are covered
        tct = rng.uniform(-snr.delta_t / 2.0, snr.delta_t / 2.0, size=vsamples)
        tc = tct + tci * snr.delta_t + float(snr.start_time) - dt

        # Update the current proposed times and the marginalization values
        # assumes uniform prior!
        logw = -logweight[tci] + numpy.log(snr.delta_t / (tcmax - tcmin))
        logw[(tc < tcmin) | (tc > tcmax)] = -numpy.inf
        self.marginalize_vector_params["tc"] = tc
        self.marginalize_vector_params["logw_partial"] = logw

        if self._current_params is not None:
            # Update the importance weights for each vector sample
            self._current_params.update(self.marginalize_vector_params)
            self.marginalize_vector_weights += logw

        return self.marginalize_vector_params

    @staticmethod
    def _draw_in_cells(logw, lo, hi, rng):
        """Draw one cell per sample from ``[lo, hi)`` of a shared law.

        Every sample has its own bounds, because the window each one may
        draw in follows from where the previous detector was drawn. The
        cumulative sum is over the whole series and is formed once; a
        sample's own normalisation is then the difference of two of its
        entries.

        Returns the cells and the log probability of drawing each within
        its own window, or ``-inf`` where the window holds no cell. The
        cell returned for such a sample is arbitrary; every caller drops
        it on the ``-inf``.
        """
        lmax = logw.max()
        cum = numpy.concatenate(([0.0], numpy.cumsum(numpy.exp(logw - lmax))))
        # an empty window draws from the whole series, so the arithmetic
        # stays finite, and is rejected on the last line
        empty = hi <= lo
        lo = numpy.where(empty, 0, lo)
        hi = numpy.where(empty, len(logw), hi)
        norm = cum[hi] - cum[lo]
        target = cum[lo] + rng.random(len(lo)) * norm
        idx = numpy.clip(numpy.searchsorted(cum, target) - 1, 0, len(logw) - 1)
        mass = (logw[idx] - lmax) - numpy.log(norm)
        return idx, numpy.where(empty, -numpy.inf, mass)

    @staticmethod
    def _ellipse_slice(smat, dt12):
        """The dt13 the physical sky allows, once dt12 is fixed.

        The physical region is the ellipse ``dt^T S dt <= 1``. Fixing dt12
        cuts a segment from it whose ends are the roots of a quadratic in
        dt13. Returns the segment's centre and half width, and which
        samples have no segment because their dt12 is already outside.
        """
        quad = smat[1, 1]
        lin = 2.0 * smat[0, 1] * dt12
        disc = lin * lin - 4.0 * quad * (smat[0, 0] * dt12 * dt12 - 1.0)
        root = numpy.sqrt(numpy.maximum(disc, 0.0))
        return -lin / (2.0 * quad), root / (2.0 * quad), disc <= 0.0

    def _draw_second_delay(self, third, smat, epoch, t_off, dt12):
        """Draw dt13 on the ellipse slice the first delay allows.

        On that slice the isotropic sky prior is the arcsine law. A cell
        of the third detector's series is drawn from those overlapping the
        slice, in proportion to its SNR, and dt13 is placed within the cell
        by the arcsine, so the prior/proposal ratio is the cell's
        probability over its arcsine mass.
        """
        mid, half, invalid = self._ellipse_slice(smat, dt12)
        # a sample whose slice has no width is already invalid; this only
        # keeps the divisions below finite until it is dropped
        half = numpy.maximum(half, 1e-300)

        snr, logl = third
        base, delta = float(snr.start_time - epoch), float(snr.delta_t)
        ncell = len(logl)
        # the slice, as a window of this detector's arrival times
        lo = numpy.clip(
            numpy.floor((t_off - mid - half - base) / delta), 0, ncell
        ).astype(int)
        hi = numpy.clip(
            numpy.ceil((t_off - mid + half - base) / delta) + 1, 0, ncell
        ).astype(int)
        cell, logq = self._draw_in_cells(logl, lo, hi, self._choice_rng)

        # where the drawn cell sits on the slice, and half a cell, both in
        # units of the half width, which is what the arcsine takes
        centre = (t_off - (base + cell * delta) - mid) / half
        step = delta / (2.0 * half)
        edge_lo = numpy.arcsin(numpy.clip(centre - step, -1.0, 1.0))
        edge_hi = numpy.arcsin(numpy.clip(centre + step, -1.0, 1.0))
        # arcsine is monotone and the step is positive, so hi >= lo always
        mass = (edge_hi - edge_lo) / numpy.pi
        invalid |= ~(mass > 0) | ~numpy.isfinite(logq)
        safe = numpy.maximum(mass, 1e-300)

        theta = edge_lo + self._choice_rng.random(len(dt12)) * (edge_hi - edge_lo)
        dt13 = mid + half * numpy.sin(theta)
        # q = (sh_j / W) p(dt13) / P_j  =>  p/q = W P_j / sh_j
        dens = logq - numpy.log(safe)
        return dt13, dens, invalid

    def analytic_sky_draw(self, snrs, ifos, vsamples):
        """Draw (tc, ra, dec) by inverting the inter-detector delays exactly.

        An alternative to the pregenerated delay-to-sky map. Each delay is one
        linear constraint on the unit source direction,

            nhat . d_ij = -c * dt_ij       d_ij = r_i - r_j

        so ``min(ndet - 1, 2)`` delays -- plus one azimuth when there is only a
        single delay -- determine the sky. The physical region is exactly the
        ellipse ``dt^T S dt <= 1``, so a drawn delay tuple cannot fail to
        correspond to a sky position, and the Jacobian is analytic, so the
        prior/proposal ratio is closed form rather than approximate.

        The isotropic sky prior in delay space is exactly uniform in the first
        delay and arcsine in the second, and drawing them that way makes every
        geometric factor collapse to the constant ``-log(2 t12max)``. The
        residual weight is then only the SNR tilt on the drawn times, and the
        ratio of the ra and dec priors to the isotropic one.

        Returns False if no sample is usable, and the caller then uses the
        map.
        """
        self._choice_rng = self._point_rng()
        tcmin, tcmax = self.marginalized_vector_priors["tc"].bounds["tc"]
        tcmin, tcmax = float(tcmin), float(tcmax)
        if self._sky_detectors is None:
            # slow to build, so kept between calls
            self._sky_detectors = {
                i: Detector(i, reference_time=0.5 * (tcmin + tcmax)) for i in self.data
            }
            # tc is sampled at the geocentre or in a detector's frame
            self._sky_refloc = numpy.zeros(3)
            if self.tc_ref_frame != "geocentric":
                self._sky_refloc = numpy.asarray(Detector(self.tc_ref_frame).location)
        dets = self._sky_detectors
        loc = {i: numpy.asarray(d.location) for i, d in dets.items()}
        refloc = self._sky_refloc / C_SI
        gmst = next(iter(dets.values())).gmst_estimate(0.5 * (tcmin + tcmax))

        # each detector's SNR series, cut to the times the draw may use
        series = {}
        pad = self.tc_window_padding
        for ifo in ifos:
            snr = snrs[ifo]
            lo_t, hi_t = tcmin - pad, tcmax + pad
            if hasattr(self, "tstart"):
                lo_t, hi_t = self.tstart[ifo], self.tend[ifo]
            snr = snr.time_slice(
                max(lo_t, snr.start_time + snr.delta_t),
                min(hi_t, snr.end_time - snr.delta_t * 2),
                mode="nearest",
            )
            series[ifo] = (snr, snr.squared_norm().numpy() / 2.0)

        order = sorted(ifos, key=lambda i: -series[i][1].max())
        ndet = len(order)
        log_tcspan = numpy.log(tcmax - tcmin)

        snr0, logl0 = series[order[0]]
        delta0 = float(snr0.delta_t)
        l0max = logl0.max()
        shifted0 = numpy.exp(logl0 - l0max)
        i0 = draw_sample(logl0, size=vsamples, rng=self._choice_rng)
        # times below are offsets from this epoch: a double resolves an
        # absolute GPS time only to 2.4e-7 s
        epoch = snr0.start_time
        epoch_t = float(epoch)
        t_off = i0 * delta0 + self._choice_rng.uniform(
            -delta0 / 2.0, delta0 / 2.0, vsamples
        )
        dens = (logl0[i0] - l0max) - numpy.log(shifted0.sum()) - numpy.log(delta0)
        invalid = numpy.zeros(vsamples, dtype=bool)

        if ndet == 1:
            # no delay to invert, so the sky comes from the prior and only
            # the arrival time carries anything
            state = numpy.random.get_state()
            numpy.random.seed(self._choice_rng.integers(2**32))
            ra = self.marginalized_vector_priors["ra"].rvs(size=vsamples)["ra"]
            dec = self.marginalized_vector_priors["dec"].rvs(size=vsamples)["dec"]
            numpy.random.set_state(state)
            lon = ra - gmst
            nhat = numpy.array(
                [
                    numpy.cos(dec) * numpy.cos(lon),
                    numpy.cos(dec) * numpy.sin(lon),
                    numpy.sin(dec),
                ]
            )
            logw = -log_tcspan - dens
        else:
            # each delay is one linear constraint on the direction; the
            # pseudo-inverse of the baselines turns a delay pair back into
            # the component of the direction they fix
            baselines = [loc[order[0]] - loc[i] for i in order[1:3]]
            mpinv = numpy.linalg.pinv(numpy.vstack(baselines))
            t12max = dets[order[0]].light_travel_time_to_detector(dets[order[1]])

            snr1, logl1 = series[order[1]]
            base1 = float(snr1.start_time - epoch)
            delta1 = float(snr1.delta_t)
            # the second detector's arrival lies within one light crossing
            # of the first; a cell is in the window if it overlaps it at all
            lo1 = numpy.clip(
                numpy.floor((t_off - t12max - base1) / delta1), 0, len(logl1)
            ).astype(int)
            hi1 = numpy.clip(
                numpy.ceil((t_off + t12max - base1) / delta1) + 1, 0, len(logl1)
            ).astype(int)
            i1, mass1 = self._draw_in_cells(logl1, lo1, hi1, self._choice_rng)
            t_two = (
                base1
                + i1 * delta1
                + self._choice_rng.uniform(-delta1 / 2.0, delta1 / 2.0, vsamples)
            )
            dens1 = mass1 - numpy.log(delta1)
            dens += dens1
            dt12 = t_off - t_two
            invalid |= ~numpy.isfinite(dens1) | (numpy.abs(dt12) > t12max)

            branch_corr = 0.0
            if ndet == 2:
                # one delay leaves the azimuth about the baseline free, and
                # the isotropic prior is uniform in it
                dhat = baselines[0] / numpy.linalg.norm(baselines[0])
                uvec = numpy.cross(dhat, [0.0, 0.0, 1.0])
                uvec = uvec / numpy.linalg.norm(uvec)
                vvec = numpy.cross(dhat, uvec)
                # clipped for samples already marked invalid
                cos_t = numpy.clip(-dt12 / t12max, -1.0, 1.0)
                sin_t = numpy.sqrt(1.0 - cos_t * cos_t)
                az = self._choice_rng.uniform(0, 2 * numpy.pi, vsamples)
                nhat = cos_t * dhat[:, None] + sin_t * (
                    numpy.cos(az) * uvec[:, None] + numpy.sin(az) * vvec[:, None]
                )
            else:
                normal = numpy.cross(*baselines)
                e3 = normal / numpy.linalg.norm(normal)
                dt13, dens2, bad2 = self._draw_second_delay(
                    series[order[2]], C_SI**2.0 * (mpinv.T @ mpinv), epoch, t_off, dt12
                )
                dens += dens2
                invalid |= bad2
                npar = mpinv @ (-C_SI * numpy.vstack([dt12, dt13]))
                perp = numpy.sqrt(numpy.clip(1.0 - (npar * npar).sum(0), 0.0, None))
                # The delays fix the direction up to a reflection in the
                # detector plane. Draw only among the roots whose tc is in
                # the prior, and halve the weight when only one is.
                loc0 = loc[order[0]] / C_SI - refloc
                centre = t_off + loc0 @ npar
                swing = perp * (loc0 @ e3)
                pair = numpy.stack([centre + swing, centre - swing])
                ok_up, ok_dn = (pair >= tcmin - epoch_t) & (pair <= tcmax - epoch_t)
                both = ok_up & ok_dn
                invalid |= ~(ok_up | ok_dn)
                up = numpy.where(both, self._choice_rng.random(vsamples) < 0.5, ok_up)
                nhat = npar + numpy.where(up, perp, -perp) * e3[:, None]
                branch_corr = numpy.where(both, 0.0, -numpy.log(2.0))
            logw = -log_tcspan - numpy.log(2.0 * t12max) - dens + branch_corr

        dec = numpy.arcsin(numpy.clip(nhat[2], -1.0, 1.0))
        ra = numpy.mod(numpy.arctan2(nhat[1], nhat[0]) + gmst, 2 * numpy.pi)
        if ndet > 1:
            # the delays were drawn for an isotropic sky, of density
            # cos(dec) / 4pi in (ra, dec); reweight to the prior
            sky = self.marginalized_vector_priors
            logw = (
                logw
                + sky["ra"].logpdf(ra=ra)
                + sky["dec"].logpdf(dec=dec)
                - numpy.log(numpy.cos(dec) / (4 * numpy.pi))
            )

        fplus, fcross, delay = {}, {}, {}
        for ifo, det in dets.items():
            fplus[ifo], fcross[ifo] = det.antenna_pattern_from_direction(nhat)
            delay[ifo] = det.time_delay_from_direction(nhat)
        # in the frame tc is sampled in, and tested against the prior as an
        # offset, as the roots were
        tc_off = t_off - delay[order[0]] - refloc @ nhat
        outside = (tc_off < tcmin - epoch_t) | (tc_off > tcmax - epoch_t)
        tc = epoch_t + tc_off
        logw = numpy.where(invalid | outside, -numpy.inf, logw)
        if not numpy.isfinite(logw).any():
            return False

        self.snr_params = ["tc", "ra", "dec"]
        self.sample_idx = numpy.arange(vsamples)
        self.precalc_antenna_factors = fplus, fcross, delay
        self.marginalize_vector_params["tc"] = tc
        self.marginalize_vector_params["dec"] = dec
        self.marginalize_vector_params["ra"] = ra
        self.marginalize_vector_params["logw_partial"] = logw
        if self._current_params is not None:
            self._current_params.update(self.marginalize_vector_params)
            self.marginalize_vector_weights += logw
        return True

    def draw_sky_times(self, snrs, size=None, ifos=None):
        """
        Draw ra, dec, and tc together using SNR timeseries to determine
        monte-carlo weights.
        """
        # First setup
        # precalculate dense sky grid and make dict and or array of the results
        if ifos is None:
            ifos = list(snrs.keys())
            if hasattr(self, "keep_ifos"):
                ifos = self.keep_ifos
        ikey = "".join(ifos)

        vsamples = size if size is not None else self.vsamples

        if self.marginalize_sky_analytic and len(ifos) > 0:
            # invert the delays instead of looking them up in the map
            if self.analytic_sky_draw(snrs, ifos, vsamples):
                return self.marginalize_vector_params
            if not getattr(self, "_analytic_fellback", False):
                self._analytic_fellback = True
                logger.warning(
                    "analytic sky draw produced no usable samples; "
                    "falling back to the pregenerated map"
                )

        # No good SNR peaks, go with prior draw
        if len(ifos) == 0:
            self._use_prior_draws(vsamples)
            return None

        def make_init():
            self.snr_params = ["tc", "ra", "dec"]
            size = self.marginalize_sky_initial_samples
            logger.info("drawing samples: %s", size)
            # the same grid in every process
            state = numpy.random.get_state()
            numpy.random.seed(self._draw_seed % 2**32)
            ra = self.marginalized_vector_priors["ra"].rvs(size=size)["ra"]
            dec = self.marginalized_vector_priors["dec"].rvs(size=size)["dec"]
            numpy.random.set_state(state)
            tcmin, tcmax = self.marginalized_vector_priors["tc"].bounds["tc"]
            tcave = (tcmax + tcmin) / 2.0
            d = {ifo: Detector(ifo, reference_time=tcave) for ifo in self.data}

            # What data structure to hold times? Dict of offset -> list?
            logger.info("sorting into time delay dict")
            dts = []
            for i in range(len(ifos) - 1):
                dt = d[ifos[0]].time_delay_from_detector(d[ifos[i + 1]], ra, dec, tcave)
                dt = numpy.rint(dt / snrs[ifos[0]].delta_t)
                dts.append(dt)

            fp, fc, dtc = {}, {}, {}
            for ifo in self.data:
                fp[ifo], fc[ifo] = d[ifo].antenna_pattern(ra, dec, 0.0, tcave)
                dtc[ifo] = d[ifo].time_delay_from_earth_center(ra, dec, tcave)

            # time delay from geocenter to the frame tc is sampled in
            refframe = self.tc_ref_frame
            if refframe == "geocentric":
                dtref = numpy.zeros(len(ra))
            else:
                dtref = Detector(refframe, reference_time=tcave)
                dtref = dtref.time_delay_from_earth_center(ra, dec, tcave)

            dmap = {}
            for i, t in enumerate(tqdm.tqdm(zip(*dts, strict=True))):
                if t not in dmap:
                    dmap[t] = []
                dmap[t].append(i)

            if len(ifos) == 1:
                dmap[()] = numpy.arange(0, size, 1).astype(int)

            # The bins as sorted rows of delays, with where each bin's members
            # start in flat and how many there are, so that the bins of all
            # the drawn delays can be found at once. The leading column of
            # zeros keeps a row when there is a single detector.
            keys = numpy.zeros((len(dmap), len(ifos)), dtype=numpy.int64)
            keys[:, 1:] = list(dmap)
            order = numpy.argsort(_rows(keys))
            members = list(dmap.values())
            count = numpy.array([len(members[k]) for k in order])
            flat = numpy.concatenate([members[k] for k in order]).astype(int)
            bins = _rows(keys)[order], numpy.cumsum(count) - count, count, flat

            return tcmin, tcmax, fp, fc, ra, dec, dtc, dtref, bins

        if not hasattr(self, "tinfo"):
            self.tinfo = {}

        if ikey not in self.tinfo:
            logger.info("pregenerating sky pointings")
            self.tinfo[ikey] = make_init()

        (tcmin, tcmax, fp, fc, ra, dec, dtc, dtref, bins) = self.tinfo[ikey]

        # draw times from each snr time series
        # Is it worth doing this if some detector has low SNR?
        sref = None
        iref = None
        idx = []
        dx = []
        mcweight = None
        rng = self._point_rng()
        peak = {}
        for ifo in ifos:
            snr = snrs[ifo]
            pad = self.tc_window_padding
            tmin, tmax = tcmin - pad, tcmax + pad
            if hasattr(self, "tstart"):
                tmin = self.tstart[ifo]
                tmax = self.tend[ifo]

            start = max(tmin, snr.start_time + snr.delta_t)
            end = min(tmax, snr.end_time - snr.delta_t * 2)
            snr = snr.time_slice(start, end, mode="nearest")

            w = snr.squared_norm().numpy() / 2.0
            i = draw_sample(w, size=vsamples, rng=rng)
            peak[ifo] = w.max()
            # the times are drawn from this detector's series in proportion
            # to its likelihood, so normalizing over that series gives the
            # probability they were drawn with
            w -= logsumexp(w)

            if sref is not None:
                mcweight += w[i]
                delt = float(snr.start_time - sref.start_time)
                i += round(delt / sref.delta_t)
                dx.append(iref - i)
            else:
                sref = snr
                iref = i
                mcweight = w[i]

            idx.append(i)

        # find the bin of each drawn delay tuple, and throw out those with
        # none; a draw picks a random member, weighted by the bin's share of
        # the sky prior
        rand = rng.uniform(0, 1, size=vsamples)
        keys, start, count, flat = bins
        drawn = numpy.zeros((vsamples, len(ifos)), dtype=numpy.int64)
        if dx:
            drawn[:, 1:] = numpy.transpose(dx)
        drawn = _rows(drawn)
        j = numpy.searchsorted(keys, drawn).clip(max=len(keys) - 1)
        ti = numpy.flatnonzero(keys[j] == drawn)
        j = j[ti]
        ix = flat[start[j] + (rand[ti] * count[j]).astype(int)]
        wi = count[j] / self.marginalize_sky_initial_samples

        # If we had really poor efficiency at finding a point, a detector
        # without a clear peak has spread its times over the whole window, so
        # few delays match any sky point. Draw from the other detectors; the
        # likelihood still uses all of them. One detector always finds points.
        if len(ix) < 0.05 * vsamples and len(ifos) > 1:
            quietest = min(ifos, key=peak.get)
            louder = [ifo for ifo in ifos if ifo != quietest]
            return self.draw_sky_times(snrs, size=size, ifos=louder)
        if len(ix) < 0.05 * vsamples:
            self._use_prior_draws(vsamples)
            return None

        # fill back to fixed size with repeat samples
        # sample order is random, so this should be OK statistically
        ix = numpy.resize(numpy.array(ix, dtype=int), vsamples)
        self.sample_idx = ix
        self.precalc_antenna_factors = fp, fc, dtc
        resize_factor = len(ti) / vsamples

        ra = ra[ix]
        dec = dec[ix]
        dtc = {ifo: dtc[ifo][ix] for ifo in dtc}
        dtref = dtref[ix]

        ti = numpy.resize(numpy.array(ti, dtype=int), vsamples)
        wi = numpy.resize(numpy.array(wi), vsamples)

        # Second draw a subsample size offset so that all times are covered
        tct = rng.uniform(-snr.delta_t / 2.0, snr.delta_t / 2.0, size=len(ti))

        # convert from the reference ifo's time to the frame tc is sampled in
        tc = (
            tct + iref[ti] * snr.delta_t + float(sref.start_time) - dtc[ifos[0]] + dtref
        )

        # Update the current proposed times and the marginalization values.
        # The points are drawn from the incoherent likelihood, not from the
        # prior, so each carries the ratio of the two. mcweight is a
        # probability per time sample per sky bin: the sample spacing and
        # the bin's share of the sky prior turn it into a density the tc
        # prior can be divided by. Refilling to vsamples after dropping the
        # draws that fell in an empty bin makes the sum an average over the
        # ones kept, so the fraction kept multiplies back in. Assumes a
        # uniform tc prior.
        logw_sky = (
            -mcweight[ti]
            + numpy.log(wi)
            + numpy.log(sref.delta_t / (tcmax - tcmin))
            + numpy.log(resize_factor)
        )
        logw_sky[(tc < tcmin) | (tc > tcmax)] = -numpy.inf

        self.marginalize_vector_params["tc"] = tc
        self.marginalize_vector_params["ra"] = ra
        self.marginalize_vector_params["dec"] = dec
        self.marginalize_vector_params["logw_partial"] = logw_sky

        if self._current_params is not None:
            # Update the importance weights for each vector sample
            self._current_params.update(self.marginalize_vector_params)
            self.marginalize_vector_weights += logw_sky

        return self.marginalize_vector_params

    def get_precalc_antenna_factors(self, ifo):
        """Get the antenna factors for marginalized samples if they exist"""
        ix = self.sample_idx
        fp, fc, dtc = self.precalc_antenna_factors
        return fp[ifo][ix], fc[ifo][ix], dtc[ifo][ix]

    def setup_peak_lock(
        self,
        sample_rate=4096,
        snrs=None,
        peak_lock_snr=None,
        peak_lock_ratio=1e4,
        peak_lock_region=4,
        peak_lock_search_samples=None,
        peak_lock_search_decimate=8,
        **kwargs,
    ):
        """
        Determine where to constrain marginalization based on
        the observed reference SNR peaks.

        Parameters
        ----------
        sample_rate : float
            The SNR sample rate
        snrs : Dict of SNR time series
            Either provide this or the model needs a function
            to get the reference SNRs.
        peak_lock_snr: float
            The minimum SNR to bother restricting from the prior range
        peak_lock_ratio: float
            The likelihood ratio (not log) relative to the peak to
            act as a threshold bounding region.
        peak_lock_region: int
            Number of samples to inclue beyond the strict region
            determined by the relative likelihood
        peak_lock_search_samples: int
            How far to search for the peak before each likelihood, in
            samples, centered on the region locked here. The region is then
            moved to wherever the peak turned out to be. It has to cover the
            furthest the peak can move; a warning is logged if the search
            ends at the edge. Off if not given.
        peak_lock_search_decimate: int
            Stride of that search, in samples. It only has to place the
            peak inside the region, so it must be no wider than one.

        """
        self.peak_lock_search_samples = (
            None if peak_lock_search_samples is None else int(peak_lock_search_samples)
        )
        self.peak_lock_search_decimate = int(peak_lock_search_decimate)
        self.peak_lock_sample_rate = float(sample_rate)

        # a model whose reference series is fixed has no peak to follow and
        # provides no coarse_series to look for one with
        if self.peak_lock_search_samples and not hasattr(self, "coarse_series"):
            logger.warning(
                "%s cannot search for the peak, so peak_lock_search_samples is ignored",
                type(self).__name__,
            )
            self.peak_lock_search_samples = None

        if "tc" not in self.marginalized_vector_priors:
            return

        tcmin, tcmax = self.marginalized_vector_priors["tc"].bounds["tc"]
        pad = self.tc_window_padding
        tstart = tcmin - pad
        tmax = tcmax - tcmin + pad * 2.0
        num_samples = int(tmax * sample_rate)
        self.tstart = dict.fromkeys(self.data, tstart)
        self.num_samples = dict.fromkeys(self.data, num_samples)
        self.peak_lock_peak = {}
        self.peak_lock_peak_snr = {}

        if snrs is None:
            if not hasattr(self, "ref_snr"):
                raise ValueError("Model didn't have a reference SNR!")
            snrs = self.ref_snr

        # Restrict the time range for constructing SNR time series
        # to identifiable peaks
        if peak_lock_snr is not None:
            peak_lock_snr = float(peak_lock_snr)
            peak_lock_ratio = float(peak_lock_ratio)
            peak_lock_region = int(peak_lock_region)

            for ifo in snrs:
                s = max(tstart, snrs[ifo].start_time)
                e = min(tstart + tmax, snrs[ifo].end_time)
                z = snrs[ifo].time_slice(s, e, mode="nearest")
                peak_snr, imax = z.abs_max_loc()
                times = z.sample_times
                peak_time = times[imax]

                logger.info(
                    "%s: Max Ref SNR Peak of %s at %s", ifo, peak_snr, peak_time
                )
                self.peak_lock_peak[ifo] = float(peak_time)
                self.peak_lock_peak_snr[ifo] = float(peak_snr)

                if peak_snr > peak_lock_snr:
                    target = peak_snr**2.0 / 2.0 - numpy.log(peak_lock_ratio)
                    target = (target * 2.0) ** 0.5

                    region = numpy.where(abs(z) > target)[0]
                    ts = times[region[0]] - peak_lock_region / sample_rate
                    te = times[region[-1]] + peak_lock_region / sample_rate
                    self.tstart[ifo] = ts
                    self.num_samples[ifo] = int((te - ts) * sample_rate)

            # Check times are commensurate with each other
            for ifo in snrs:
                ts = self.tstart[ifo]
                te = ts + self.num_samples[ifo] / sample_rate
                locked = ts, te

                for ifo2 in snrs:
                    if ifo == ifo2:
                        continue
                    ts2 = self.tstart[ifo2]
                    te2 = ts2 + self.num_samples[ifo2] / sample_rate
                    det = Detector(ifo)
                    dt = Detector(ifo2).light_travel_time_to_detector(det)

                    ts = max(ts, ts2 - dt)
                    te = min(te, te2 + dt)

                # an empty intersection is a negative number of samples,
                # which the kernel reports as an unexplained ValueError
                if te <= ts:
                    ts, te = locked
                    logger.warning(
                        "%s: the locked regions have no time in common; "
                        "keeping %s-%s. Widen them with peak_lock_ratio or "
                        "peak_lock_region, or check the reference "
                        "parameters",
                        ifo,
                        ts,
                        te,
                    )

                self.tstart[ifo] = ts
                self.num_samples[ifo] = int((te - ts) * sample_rate) + 1
                logger.info(
                    "%s: use region %s-%s, %s points",
                    ifo,
                    ts,
                    te,
                    self.num_samples[ifo],
                )

        self.tend = self.tstart.copy()
        for ifo in snrs:
            self.tend[ifo] += self.num_samples[ifo] / sample_rate
        self.peak_lock_start = self.tstart.copy()

    def follow_peak(self, wfs):
        """
        Move the locked region to wherever the peak is now

        The region is locked once, around a reference waveform, and the peak
        it was locked on moves with the parameters. A coarse pass over a
        wider range says where it went.

        The offset is measured from the region as locked, not from wherever
        the last call left it, so the region is a function of the current
        parameters alone. It is found in one detector and applied to all of
        them, which keeps the delays between them as they were locked.

        Does nothing when the marginalization points were precalculated,
        since those were drawn over the locked region.
        """
        if not getattr(self, "peak_lock_search_samples", None):
            return
        # the points were drawn over the region as locked; moving away from
        # them would lose them silently
        if hasattr(self, "premarg"):
            return
        if not hasattr(self, "peak_lock_start"):
            return

        # keep_ifos is not set until draw_ifos, which runs after the
        # reference series is built
        seen = [
            i
            for i in (getattr(self, "keep_ifos", None) or list(wfs))
            if i in self.peak_lock_peak
        ]
        if not seen:
            return
        # the loudest, whose peak is the least uncertain in time
        ifo = max(seen, key=self.peak_lock_peak_snr.get)

        rate = self.peak_lock_sample_rate
        locked = self.peak_lock_peak[ifo]
        delta_t = self.peak_lock_search_decimate / rate
        num = int(self.peak_lock_search_samples / self.peak_lock_search_decimate)
        start = locked - self.peak_lock_search_samples / rate / 2.0
        series = abs(numpy.array(self.coarse_series(ifo, wfs, start, delta_t, num)))

        # the peak rarely sits on a coarse sample, and its neighbours say
        # where between them it does
        i = int(numpy.argmax(series))
        if 0 < i < len(series) - 1:
            a, b, c = series[i - 1], series[i], series[i + 1]
            curve = a - 2.0 * b + c
            if curve < 0:
                i += numpy.clip(0.5 * (a - c) / curve, -0.5, 0.5)
        elif not getattr(self, "peak_lock_edge_warned", False):
            # the edge is still the best guess, so the region goes there
            logger.warning(
                "%s: the peak search ended at the edge of its "
                "window, so the peak may be beyond it; widen "
                "peak_lock_search_samples",
                ifo,
            )
            self.peak_lock_edge_warned = True

        # rounded to a whole sample of the region's own grid: a fractional
        # offset samples the series at shifted phases, which costs more than
        # placing the region more precisely gains
        shift = round((start + i * delta_t - locked) * rate) / rate

        for name in self.peak_lock_start:
            self.tstart[name] = self.peak_lock_start[name] + shift
            self.tend[name] = self.tstart[name] + self.num_samples[name] / rate

    def draw_polarization(self, a, b, alpha, beta, gamma):
        """Draw each vector sample's polarization from its likelihood.

        A polarization psi rotates every detector's response by 2 psi, so
        with u = (cos 2 psi, sin 2 psi), for any waveform

            Re <s|h> = u . w        w = (Re a, Re b)
            <h|h> = u^T M u         M = [[alpha, gamma], [gamma, beta]]

        where a, b, alpha, beta and gamma are the sums over detectors at zero
        polarization. That is the likelihood of a two dimensional amplitude
        z with mean M^-1 w and covariance M^-1, so 2 psi is drawn as the
        angle of such a z. The density of that angle is known in closed form
        (the projected normal), so the weights are corrected by prior over
        proposal exactly. A tenth of the draws come from the prior instead,
        which bounds every weight by 10.

        Returns <s|h> and <h|h> at the polarizations drawn.
        """
        prior = self.marginalized_vector_priors["polarization"]
        lo, hi = prior.bounds["polarization"]
        copies = round((hi - lo) / numpy.pi)
        # a stream of its own, as the sky and time draws at this point use
        # the default one
        n, rng = self.vsamples, self._point_rng(stream=1)
        floor = 0.1
        a, b, alpha, beta, gamma = (
            numpy.broadcast_to(x, n) for x in (a, b, alpha, beta, gamma)
        )
        wx, wy = a.real, b.real
        det = alpha * beta - gamma * gamma
        mx, my = (beta * wx - gamma * wy) / det, (alpha * wy - gamma * wx) / det

        # z = mean + L e, with L L^T = M^-1
        l11 = (beta / det) ** 0.5
        l21 = -gamma / det / l11
        l22 = (alpha / det - l21 * l21) ** 0.5
        e1, e2 = rng.normal(size=(2, n))
        angle = numpy.arctan2(my + l21 * e1 + l22 * e2, mx + l11 * e1)
        psi = lo + numpy.mod(angle / 2 - lo, numpy.pi)
        psi += numpy.pi * rng.integers(copies, size=n)
        from_prior = rng.uniform(size=n) < floor
        state = numpy.random.get_state()
        numpy.random.seed(rng.integers(2**32))
        psi[from_prior] = prior.rvs(int(from_prior.sum()))["polarization"]
        numpy.random.set_state(state)

        # the proposal density at psi; the log of the bracket in the
        # projected normal is taken in two ways, as either would overflow
        # or lose its precision on the other side of zero
        c, s = numpy.cos(2 * psi), numpy.sin(2 * psi)
        hh = alpha * c**2 + beta * s**2 + 2 * gamma * c * s
        t = (wx * c + wy * s) / hh**0.5
        bracket = numpy.zeros(n)
        neg = t < 0
        bracket[neg] = numpy.log1p(
            t[neg] * (numpy.pi / 2) ** 0.5 * erfcx(-t[neg] / 2**0.5)
        )
        pos = t > 0
        bracket[pos] = numpy.logaddexp(
            0,
            numpy.log(t[pos])
            + log_ndtr(t[pos])
            + 0.5 * t[pos] ** 2
            + 0.5 * numpy.log(2 * numpy.pi),
        )
        logq = numpy.log(2 / copies) - numpy.log(2 * numpy.pi * hh)
        logq += 0.5 * numpy.log(det) - 0.5 * (wx * mx + wy * my) + bracket
        logp = prior.logpdf(polarization=psi)
        logq = numpy.logaddexp(numpy.log1p(-floor) + logq, numpy.log(floor) + logp)

        self.marginalize_vector_params["polarization"] = psi
        self._current_params["polarization"] = psi
        self.marginalize_vector_weights += logp - logq
        return c * a + s * b, hh

    def draw_ifos(
        self,
        snrs,
        peak_snr_threshold=3.0,
        log=True,
        precalculate_marginalization_points=False,
        **kwargs,
    ):
        """
        Helper utility to determine which ifos we should use based on the
        reference SNR time series.

        Only detectors whose peak SNR is above peak_snr_threshold are used to
        draw the times and sky location; the likelihood still uses all of
        them. With a single detector left the sky is drawn from its prior, so
        the default keeps detectors with a weak signal in the draw.
        """
        if "tc" not in self.marginalized_vector_priors:
            return None

        peak_snr_threshold = float(peak_snr_threshold)

        tcmin, tcmax = self.marginalized_vector_priors["tc"].bounds["tc"]
        ifos = list(snrs.keys())
        keep_ifos = []
        psnrs = []
        for ifo in ifos:
            snr = snrs[ifo]
            start = max(tcmin - self.tc_window_padding, snr.start_time)
            end = min(tcmax + self.tc_window_padding, snr.end_time)
            snr = snr.time_slice(start, end, mode="nearest")
            psnr = abs(snr).max()
            if psnr > peak_snr_threshold:
                keep_ifos.append(ifo)
            psnrs.append(psnr)

        if log:
            logger.info(
                "Ifos used for SNR based draws: %s, snrs: %s, peak_snr_threshold=%s",
                keep_ifos,
                psnrs,
                peak_snr_threshold,
            )

        self.keep_ifos = keep_ifos

        if precalculate_marginalization_points:
            num_points = int(float(precalculate_marginalization_points))
            self.premarg = self.snr_draw(size=num_points, snrs=snrs).copy()
            self.premarg["sample_idx"] = self.sample_idx

        return keep_ifos

    @property
    def current_params(self):
        """
        The current parameters

        If a parameter has been vector marginalized, the likelihood should
        expect an array for the given parameter. This allows transparent
        vectorization for many models.
        """
        params = self._current_params
        for k in self.marginalize_vector_params:
            if k not in params:
                params[k] = self.marginalize_vector_params[k]
        return params

    def update(self, **params):
        """Move to a new point, resetting the marginalization weights.

        The weights start out equal and each draw adds to them. They are
        reset here, once per point.
        """
        super().update(**params)
        self.marginalize_vector_weights = -numpy.log(self.vsamples)

    def reconstruct(self, rec=None, seed=None, set_loglr=None):
        """
        Reconstruct the distance or vectored marginalized parameter
        of this class.
        """
        if seed is not None:
            numpy.random.seed(seed)

        if rec is None:
            rec = {}

        if set_loglr is None:

            def get_loglr():
                p = self.current_params.copy()
                p.update(rec)
                self.update(**p)
                return self.loglr
        else:
            get_loglr = set_loglr

        if self.marginalize_vector_params:
            logger.debug("Reconstruct vector")
            self.reconstruct_vector = True
            self.reset_vector_params()
            loglr = get_loglr()
            xl = draw_sample(loglr + self.marginalize_vector_weights)
            for k in self.marginalize_vector_params:
                rec[k] = self.marginalize_vector_params[k][xl]
            self.reconstruct_vector = False

        if self.distance_marginalization:
            logger.debug("Reconstruct distance")
            # call likelihood to get vector output
            self.reconstruct_distance = True
            _, weights = self.distance_marginalization
            loglr = get_loglr()
            xl = draw_sample(loglr + numpy.log(weights))
            rec["distance"] = self.dist_locs[xl]
            self.reconstruct_distance = False

        if self.marginalize_phase:
            logger.debug("Reconstruct phase")
            self.reconstruct_phase = True
            s, h = get_loglr()
            phasev = numpy.linspace(0, numpy.pi * 2.0, int(1e4), endpoint=False)
            # This assumes that the template was conjugated in inner products
            loglr = (numpy.exp(-2.0j * phasev) * s).real + h
            xl = draw_sample(loglr)
            rec["coa_phase"] = phasev[xl]
            self.reconstruct_phase = False

        rec["loglr"] = loglr[xl]
        rec["loglikelihood"] = self.lognl + rec["loglr"]
        return rec


def setup_distance_marg_interpolant(
    dist_marg, phase=False, snr_range=(1, 50), density=(1000, 1000)
):
    """
    Create the interpolant for distance marginalization

    Parameters
    ----------
    dist_marg: tuple of two arrays
        The (dist_loc, dist_weight) tuple which defines the grid
        for integrating over distance
    snr_range: tuple of (float, float)
        Tuple of min, max SNR that the interpolant is expected to work
        for.
    density: tuple of (float, float)
        The number of samples in either dimension of the 2d interpolant

    Returns
    -------
    interp: function
        Function which returns the precalculated likelihood for a given
        inner product sh/hh.

    """
    dist_rescale, _ = dist_marg
    logger.info("Interpolator valid for SNRs in %s", snr_range)
    logger.info("Interpolator using grid %s", density)
    # approximate maximum shr and hhr values, assuming the true SNR is
    # within the indicated range (and neglecting noise fluctuations)
    snr_min, snr_max = snr_range
    smax = dist_rescale.max()
    smin = dist_rescale.min()
    shr_max = snr_max**2.0 / smin
    hhr_max = snr_max**2.0 / smin / smin

    shr_min = snr_min**2.0 / smax
    hhr_min = snr_min**2.0 / smax / smax

    # The table is uniform in log(sh) and log(hh), so where a point falls in
    # it is arithmetic. The spline is fixed by assuming the table carries on
    # flat past its edge, an error that falls by a factor of ~4 per cell
    # inwards, so the table extends this many cells beyond the range.
    pad = 8

    def axis(vmin, vmax, num):
        step = numpy.log(vmax / vmin) / (num - 1)
        return numpy.log(vmin) + step * numpy.arange(-pad, num + pad), step

    log_shr, dlog_shr = axis(shr_min, shr_max, density[0])
    log_hhr, dlog_hhr = axis(hhr_min, hhr_max, density[1])
    lvals = numpy.zeros((len(log_shr), len(log_hhr)))
    logger.info("Setup up likelihood interpolator")
    for i, sh in enumerate(tqdm.tqdm(numpy.exp(log_shr))):
        for j, hh in enumerate(numpy.exp(log_hhr)):
            lvals[i, j] = marginalize_likelihood(
                sh, hh, distance=dist_marg, phase=phase
            )
    coeffs = ndimage.spline_filter(lvals, order=3, mode="nearest")

    # said once, the first time it happens
    warned = [False]

    def warn_out_of_range():
        warned[0] = True
        logger.warning(
            "A likelihood evaluation asked for a signal to noise ratio "
            "outside marginalize_distance_snr_range %s; beyond it the "
            "distance marginalized likelihood is set to zero, which biases "
            "the result. Widen the range.",
            snr_range,
        )

    def interp_wrapper(x, y, bounds_check=True):
        k = None
        # a zero-dimensional array is a single point but is not a float
        scalar = numpy.ndim(x) == 0
        if bounds_check:
            if scalar:
                if x > shr_max or x < shr_min or y > hhr_max or y < hhr_min:
                    if not warned[0]:
                        warn_out_of_range()
                    return -numpy.inf
            else:
                k = (x > shr_max) | (x < shr_min)
                k = k | (y > hhr_max) | (y < hhr_min)
                # short circuits, so this costs nothing once said
                if not warned[0] and k.any():
                    warn_out_of_range()

        # clipped before the log: sh can be negative without phase
        # marginalization, and the mask does not overwrite a nan
        index = numpy.empty((2, numpy.size(x)))
        index[0] = (numpy.log(numpy.clip(x, shr_min, shr_max)) - log_shr[0]) / dlog_shr
        index[1] = (numpy.log(numpy.clip(y, hhr_min, hhr_max)) - log_hhr[0]) / dlog_hhr
        v = ndimage.map_coordinates(
            coeffs, index, order=3, mode="nearest", prefilter=False
        )
        if k is not None:
            v[k] = -numpy.inf
        # marginalize_likelihood tells a point from a vector by asking for
        # a float; a length-one array goes through the weight instead
        if scalar:
            return float(v[0])
        return v

    return interp_wrapper


def marginalize_likelihood(
    sh,
    hh,
    logw=None,
    phase=False,
    distance=False,
    skip_vector=False,
    interpolator=None,
    return_peak=False,
    return_complex=False,
    monitor_ess=False,
):
    """
    Return the marginalized likelihood.

    Apply various marginalizations to the data, including phase, distance,
    and brute-force vector marginalizations. Several options relate
    to how the distance marginalization is approximated and others allow for
    special return products to aid in parameter reconstruction.

    Parameters
    ----------
    sh: complex float or numpy.ndarray
        The data-template inner product
    hh: complex float or numpy.ndarray
        The template-template inner product
    logw:
        log weighting factors if vector marginalization is used, if not
        given, each sample is assumed to be equally weighted
    phase: bool, False
        Enable phase marginalization. Only use if orbital phase can be related
        to just a single overall phase (e.g. not true for waveform with
        sub-dominant modes)
    skip_vector: bool, False
        Don't apply marginalization of vector component of input (i.e. leave
        as vector).
    interpolator: function, None
        If provided, internal calculation is skipped in favor of a
        precalculated interpolating function which takes in sh/hh
        and returns the likelihood.
    return_peak: bool, False
        Return the peak likelihood and index if using passing an array as
        input in addition to the marginalized over the array likelihood.
    return_complex: bool, False
        Return the sh / hh data products before applying phase marginalization.
        This option is intended to aid in reconstucting phase marginalization
        and is unlikely to be useful for other purposes.

    Returns
    -------
    loglr: float
        The marginalized loglikehood ratio

    """
    if distance and not interpolator and not numpy.isscalar(sh):
        raise ValueError(
            "Cannot do vector marginalization and distance at the same time"
        )

    if logw is None:
        logw = 0 if isinstance(hh, float) else -numpy.log(len(sh))

    if return_complex:
        pass
    elif phase:
        sh = abs(sh)
    else:
        sh = sh.real

    if interpolator:
        # pre-calculated result for this function
        vloglr = interpolator(sh, hh)

        if skip_vector:
            return vloglr
    else:
        # explicit calculation
        if distance:
            # brute force distance path
            dist_rescale, dist_weights = distance
            sh = sh * dist_rescale
            hh = hh * dist_rescale**2.0
            logw = numpy.log(dist_weights)

        if return_complex:
            return sh, -0.5 * hh

        # Apply the phase marginalization
        if phase:
            sh = numpy.log(i0e(sh)) + sh

        # Calculate loglikelihood ratio
        vloglr = sh - 0.5 * hh

    if return_peak:
        maxv = vloglr.argmax()
        maxl = vloglr[maxv]

    # Do brute-force marginalization if loglr is a vector
    if isinstance(vloglr, float):
        vloglr = float(vloglr)
    elif not skip_vector:
        if monitor_ess:
            # how many of the drawn points carry the answer: low against
            # the number drawn means it rests on a handful of them
            lw = vloglr + logw
            w = numpy.exp(lw - lw.max())
            logger.info(
                "vector marginalization: %.0f effective of %d",
                w.sum() ** 2.0 / numpy.vdot(w, w),
                len(w),
            )
        vloglr = float(logsumexp(vloglr, b=numpy.exp(logw)))

    if return_peak:
        return vloglr, maxv, maxl
    return vloglr
