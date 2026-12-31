# Copyright (C) 2026 Alexander Nitz
#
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

"""Tests of the multi-signal likelihood of the relative binning model.

Every pair of overlapping signals adds a cross term, -Re<h_i|h_j>. It is exact
at the reference parameters, so an error there is easy to miss; these tests
compare with a direct inner product away from them.
"""

import itertools
import unittest
from unittest import mock

import numpy
from utils import parse_args_cpu_only, simple_exit

from pycbc.detector import Detector
from pycbc.inference.models import Relative, SingleTemplate
from pycbc.psd import aLIGOZeroDetHighPower
from pycbc.types import Array, FrequencySeries
from pycbc.waveform import get_fd_waveform_sequence
from pycbc.waveform.waveform import fd_det_sequence

parse_args_cpu_only("Relative binning multi-signal model")

IFOS = ["H1", "L1"]
DF = 1.0 / 8
FLOW, FHIGH, FNYQ = 25.0, 300.0, 512.0
TC = 1234567890.0
END = TC + 2

NAMES = ["mass1", "mass2", "spin1z", "spin2z", "distance", "inclination"]
NAMES += ["coa_phase", "polarization", "ra", "dec", "tc"]
SIGNALS = [
    dict(zip(NAMES, values, strict=True))
    for values in [
        (40.0, 35.0, 0.1, 0.05, 500.0, 0.4, 1.1, 0.3, 1.7, -0.5, TC),
        (22.0, 18.0, -0.2, 0.3, 400.0, 1.1, 0.2, 2.0, 0.6, 0.9, TC + 0.01),
        (30.0, 12.0, 0.4, -0.1, 450.0, 0.8, 2.4, 1.2, 4.1, 0.2, TC - 0.02),
    ]
]
FIXED = {"f_lower": 20.0, "approximant": "IMRPhenomD"}
HIGHER_MODES = {"f_lower": 20.0, "approximant": "IMRPhenomXHM"}
VARIABLE = ["distance", "coa_phase", "tc"]

# shifts from the reference: phase, factor on the distance, time
OFFSETS = [(0.0, 1.0, 0.0), (0.2, 1.05, 0.001), (1.0, 0.8, -0.002), (2.5, 1.3, 0.003)]

# nats; the binning itself costs up to 0.007 here
TOL = 0.02


def project(params, ifo, freqs, fixed):
    """The detector frame waveform on the given frequencies."""
    hp, hc = get_fd_waveform_sequence(sample_points=Array(freqs), **params, **fixed)
    det = Detector(ifo)
    sky = params["ra"], params["dec"]
    fp, fc = det.antenna_pattern(*sky, params["polarization"], params["tc"])
    dt = params["tc"] + det.time_delay_from_earth_center(*sky, params["tc"]) - END
    return (fp * hp + fc * hc).numpy() * numpy.exp(-2.0j * numpy.pi * freqs * dt)


def with_response(ifos=None, sample_points=None, **params):
    """A waveform that includes the detector response, as those for LISA do.

    It is given in absolute time, hence the extra phase.
    """
    freqs = numpy.array(sample_points)
    wave = project({k: params[k] for k in NAMES}, ifos, freqs, FIXED)
    return {ifos: Array(wave * numpy.exp(-2.0j * numpy.pi * (freqs * END % 1)))}


with_response.required = []


class TestRelbinMultiSignal(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        flen = int(FNYQ / DF) + 1
        cls.freqs = numpy.arange(flen) * DF
        cls.psd = aLIGOZeroDetHighPower(flen, DF, 15.0)
        cls.data = cls.make_data(FIXED)

    @classmethod
    def make_data(cls, fixed):
        """Zero noise data holding all of the signals at once."""
        sl = slice(int(FLOW / DF), int(FHIGH / DF) + 1)
        data = {}
        for ifo in IFOS:
            d = numpy.zeros(len(cls.freqs), dtype=numpy.complex128)
            d[sl] = sum(project(p, ifo, cls.freqs[sl], fixed) for p in SIGNALS)
            data[ifo] = FrequencySeries(d, delta_f=DF, epoch=END - 1 / DF)
        return data

    def make_model(self, index, *, flow=FLOW, fhigh=FHIGH, fixed=FIXED, **kwargs):
        params = dict(SIGNALS[index], **fixed)
        kwargs = {"epsilon": 0.05, "marginalize_phase": False, **kwargs}
        return Relative(
            VARIABLE,
            {ifo: d.copy() for ifo, d in self.data.items()},
            low_frequency_cutoff=dict.fromkeys(IFOS, flow),
            high_frequency_cutoff=dict.fromkeys(IFOS, fhigh),
            psds=dict.fromkeys(IFOS, self.psd),
            static_params={k: v for k, v in params.items() if k not in VARIABLE},
            fiducial_params=params,
            **kwargs,
        )

    def direct_loglr(self, models, plist, fixed):
        """The same likelihood, summed over frequency without binning.

        A signal counts in the band of its own model, and a pair of them
        where both of their bands are.
        """

        def inner(a, b):
            good = (a != 0) & (b != 0)
            return 4 * DF * (a[good].conj() * b[good] / psd[good]).sum().real

        total, psd = 0.0, self.psd.numpy()
        for ifo in IFOS:
            waves = []
            for model, params in zip(models, plist, strict=True):
                sl = slice(model.edges[ifo][0], model.edges[ifo][-1])
                h = numpy.zeros(len(self.freqs), dtype=numpy.complex128)
                h[sl] = project(params, ifo, self.freqs[sl], fixed)
                waves.append(h)

            total += sum(inner(self.data[ifo].numpy(), h) for h in waves)
            total -= sum(0.5 * inner(h, h) for h in waves)
            total -= sum(inner(a, b) for a, b in itertools.combinations(waves, 2))
        return total

    def check(self, *models, fixed=FIXED, tol=TOL):
        """Compare with the direct sum at each of the offsets."""
        for phase, scale, dt in OFFSETS:
            plist = []
            for i, model in enumerate(models):
                p = dict(SIGNALS[i])
                p["coa_phase"] += phase * (i + 1)
                p["distance"] *= scale
                p["tc"] += dt / (i + 1)
                model.update(**{k: p[k] for k in VARIABLE})
                plist.append(p)
            loglr = models[0].multi_loglikelihood(models[1:]) - models[0].lognl
            direct = self.direct_loglr(models, plist, fixed)
            self.assertAlmostEqual(loglr, direct, delta=tol, msg=f"{phase=} {dt=}")

    def test_number_of_signals(self):
        """One signal checks the direct sum, three have every pair at once."""
        for n in (1, 2, 3):
            with self.subTest(signals=n):
                self.check(*[self.make_model(i) for i in range(n)])

    def test_higher_modes(self):
        """These need finer bins, as the modes beat against each other."""
        with mock.patch.object(self, "data", self.make_data(HIGHER_MODES)):
            models = [
                self.make_model(i, epsilon=0.01, fixed=HIGHER_MODES) for i in range(2)
            ]
            self.check(*models, fixed=HIGHER_MODES)

    def test_different_bins(self):
        """The models do not have to share their bin edges."""
        models = self.make_model(0), self.make_model(1, epsilon=0.02)
        self.assertNotEqual(len(models[0].edges["H1"]), len(models[1].edges["H1"]))
        self.check(*models)

    def test_different_bands(self):
        """Bands inside one another, that touch, and that are apart."""
        for fhigh, band in [
            (FHIGH, {"flow": 40.0, "fhigh": 240.0}),
            (120.0, {"flow": 100.0}),
            (120.0, {"flow": 120.0}),
            (120.0, {"flow": 150.0}),
        ]:
            with self.subTest(
                fhigh=fhigh, **{f"other_{k}": v for k, v in band.items()}
            ):
                self.check(self.make_model(0, fhigh=fhigh), self.make_model(1, **band))

    def test_waveform_with_detector_response(self):
        """These use another kernel.

        The tolerance is wider as their phase holds the full GPS time, and
        rounding it costs up to 0.07 nats.
        """
        fixed = dict(FIXED, approximant="with_response")
        with mock.patch.dict(fd_det_sequence, with_response=with_response):
            for band in ({}, {"flow": 40.0, "fhigh": 240.0}):
                models = [
                    self.make_model(0, fixed=fixed),
                    self.make_model(1, fixed=fixed, **band),
                ]
                self.assertTrue(models[0].still_needs_det_response)
                self.check(*models, tol=0.1)

    def test_marginalization_is_refused(self):
        """The error has to get past the hasattr in MultiSignalModel."""

        def single_template(marginalize_phase):
            static = {k: v for k, v in SIGNALS[0].items() if k != "distance"}
            return SingleTemplate(
                ["distance"],
                {ifo: d.copy() for ifo, d in self.data.items()},
                low_frequency_cutoff=dict.fromkeys(IFOS, FLOW),
                psds=dict.fromkeys(IFOS, self.psd),
                static_params=dict(static, **FIXED),
                sample_rate=1024,
                marginalize_phase=marginalize_phase,
            )

        for make in (single_template, lambda **kw: self.make_model(0, **kw)):
            model = make(marginalize_phase=False)
            self.assertEqual(model.multi_signal_support, [type(model)])
            model = make(marginalize_phase=True)
            with self.assertRaisesRegex(ValueError, "multi_signal"):
                hasattr(model, "multi_signal_support")


suite = unittest.TestSuite()
suite.addTest(unittest.TestLoader().loadTestsFromTestCase(TestRelbinMultiSignal))

if __name__ == "__main__":
    results = unittest.TextTestRunner(verbosity=2).run(suite)
    simple_exit(results)
