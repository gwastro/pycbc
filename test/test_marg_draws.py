# This program is free software; you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by the
# Free Software Foundation; either version 3 of the License, or (at your
# option) any later version.
#
# This program is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General
# Public License for more details.
#
# You should have received a copy of the GNU General Public License along
# with this program; if not, write to the Free Software Foundation, Inc.,
# 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301, USA.
"""
Tests reading and changing what a marginalized likelihood is made from: the
seed of its draws, the fiducial waveform and the inner products of each draw.
"""

import copy
import unittest

import numpy
from utils import simple_exit

from pycbc.detector import Detector
from pycbc.distributions import CosAngle, JointDistribution, Uniform, UniformAngle
from pycbc.inference import models
from pycbc.noise import noise_from_psd
from pycbc.psd import aLIGOZeroDetHighPower
from pycbc.waveform import FailedWaveformError, get_td_waveform

IFOS = ("H1", "L1", "V1")
TC, FLOW, SEGLEN, SRATE = 1300000000.3, 30.0, 8, 2048
SIGNAL = {
    "approximant": "IMRPhenomD",
    "mass1": 24.0,
    "mass2": 11.0,
    "distance": 700.0,
    "inclination": 0.6,
}
SKY = {"ra": 2.1, "dec": 0.5, "polarization": 0.7}
PRIORS = {
    "mass1": Uniform(mass1=(15.0, 35.0)),
    "tc": Uniform(tc=(TC - 0.1, TC + 0.1)),
    "ra": UniformAngle(ra=None),
    "dec": CosAngle(dec=None),
    "polarization": UniformAngle(polarization=None),
    "distance": Uniform(distance=(100.0, 3000.0)),
}
# the marginalized parameters and the one that is not, for each model
SKY_TIME = ("tc, ra, dec, polarization", "mass1")
MODELS = {
    "MarginalizedTime": SKY_TIME,
    "RelativeTime": SKY_TIME,
    "RelativeTimeDom": SKY_TIME,
    "Relative": ("polarization", "mass1"),
    "SingleTemplate": ("tc", "distance"),
    "MarginalizedPolarization": ("polarization", "mass1"),
}
TIME_MODELS = ("MarginalizedTime", "RelativeTime", "RelativeTimeDom")


class TestMargDraws(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        psd = aLIGOZeroDetHighPower(SRATE * SEGLEN // 2 + 1, 1.0 / SEGLEN, FLOW)
        hp, hc = get_td_waveform(f_lower=FLOW, delta_t=1.0 / SRATE, **SIGNAL)
        hp.start_time += TC
        hc.start_time += TC
        cls.psds = dict.fromkeys(IFOS, psd)
        cls.data = {}
        for seed, ifo in enumerate(IFOS):
            noise = noise_from_psd(SEGLEN * SRATE, 1.0 / SRATE, psd, seed=seed)
            noise.start_time = TC - SEGLEN + 1
            signal = Detector(ifo).project_wave(hp, hc, **SKY)
            cls.data[ifo] = noise.add_into(signal).to_frequencyseries()

    def model(self, name, fiducial_mass1=SIGNAL["mass1"], **kwargs):
        """A model whose draws from the prior are the same every time."""
        numpy.random.seed(0)
        vector, sampled = MODELS[name]
        variable = [sampled, *vector.split(", ")]
        static = {**SIGNAL, **SKY, "tc": TC, "f_lower": FLOW}
        static = {k: v for k, v in static.items() if k not in variable}
        if name.startswith("Relative"):
            kwargs["fiducial_params"] = {"mass1": fiducial_mass1, "tc": TC, **SKY}
            kwargs.setdefault("epsilon", 0.1)
        if name in (*TIME_MODELS, "SingleTemplate"):
            kwargs["sample_rate"] = 4096
        if name != "MarginalizedPolarization":
            kwargs["marginalize_phase"] = True
        return getattr(models, name)(
            variable,
            copy.deepcopy(self.data),
            dict.fromkeys(IFOS, FLOW),
            psds=self.psds,
            static_params=static,
            prior=JointDistribution(variable, *(PRIORS[p] for p in variable)),
            marginalize_vector_params=vector,
            marginalize_vector_samples=300,
            marginalize_sky_initial_samples=2e4,
            **kwargs,
        )

    @staticmethod
    def loglr(model, seed=None):
        if seed is not None:
            model.draw_seed = seed
        model.update(**{p: SIGNAL[p] for p in ("mass1", "distance")})
        return model.loglr

    def test_draw_seed(self):
        """
        A seed gives one likelihood, whatever the model did before.

        The sky map is drawn from the seed at its first use, so a model that
        kept the map of its last seed would differ from a new one.
        """
        for name in TIME_MODELS:
            for analytic in (True, False):
                with self.subTest(model=name, analytic=analytic):
                    kwargs = {"marginalize_sky_analytic": analytic}
                    used = self.model(name, **kwargs)
                    first_seed = used.draw_seed
                    first = self.loglr(used)
                    second = self.loglr(used, seed=1)
                    self.assertEqual(used.draw_seed, 1)
                    self.assertNotEqual(first, second)
                    new = self.model(name, **kwargs)
                    self.assertEqual(second, self.loglr(new, seed=1))
                    self.assertEqual(first, self.loglr(used, seed=first_seed))

    def test_draw_seed_of_precalculated_points(self):
        """Points drawn at setup keep the seed they were drawn with."""
        model = self.model("RelativeTime", precalculate_marginalization_points=1000)
        with self.assertRaises(ValueError):
            model.draw_seed = 1

    def test_moved_fiducial(self):
        """Moving the fiducial gives the model that is set up there."""
        lock = {"peak_lock_snr": 4.0}
        for name in ("RelativeTime", "RelativeTimeDom"):
            with self.subTest(model=name):
                new = self.model(name, fiducial_mass1=26.0, **lock)
                moved = self.model(name, **lock)
                moved.fid_params["mass1"] = 26.0
                moved.setup_fiducial()
                moved.setup_bin_layout(0.1, None, False, 2)
                moved.setup_peak_lock(sample_rate=moved.sample_rate, **lock)
                moved.draw_ifos(moved.ref_snr)
                for ifo in IFOS:
                    numpy.testing.assert_array_equal(
                        moved.ref_snr[ifo].numpy(), new.ref_snr[ifo].numpy()
                    )
                self.assertEqual(moved.tstart, new.tstart)
                self.assertEqual(self.loglr(moved), self.loglr(new))

    def test_get_sh_hh(self):
        """The inner products are those of loglr, and leave the model as is."""
        for name in MODELS:
            with self.subTest(model=name):
                model = self.model(name)
                loglr = self.loglr(model)
                stats = model.current_stats
                weights = numpy.copy(model.marginalize_vector_weights)
                sh, hh = model.get_sh_hh()
                self.assertEqual(numpy.shape(hh), (300,))
                self.assertEqual(model.marginalize_loglr(sh, hh), loglr)
                self.assertEqual(model.current_stats, stats)
                numpy.testing.assert_array_equal(
                    model.marginalize_vector_weights, weights
                )
                # asked for before the likelihood, they do not change it
                model.update(**{p: SIGNAL[p] for p in ("mass1", "distance")})
                again, _ = model.get_sh_hh()
                numpy.testing.assert_array_equal(again, sh)
                self.assertEqual(model.loglr, loglr)

    def test_get_sh_hh_without_waveform(self):
        """There is nothing to return where the waveform cannot be made."""
        for name in (*TIME_MODELS, "Relative"):
            with self.subTest(model=name):
                model = self.model(name, ignore_failed_waveforms=True)
                model.update(mass1=-1.0)
                self.assertEqual(model.loglr, -numpy.inf)
                with self.assertRaises(FailedWaveformError):
                    model.get_sh_hh()
                self.assertEqual(self.loglr(model), self.loglr(self.model(name)))


suite = unittest.TestSuite()
suite.addTest(unittest.TestLoader().loadTestsFromTestCase(TestMargDraws))

if __name__ == "__main__":
    results = unittest.TextTestRunner(verbosity=2).run(suite)
    simple_exit(results)
