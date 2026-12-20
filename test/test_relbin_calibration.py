"""Tests that relative binning applies the inference calibration model."""
import unittest

import numpy as np
from utils import simple_exit

from pycbc.inference.models.relbin import Relative
from pycbc.strain.calibration import CubicSpline
from pycbc.types import FrequencySeries


def spline(ifo="h1", n=6, seed=0):
    rng = np.random.default_rng(seed)
    model = CubicSpline(20.0, 1024.0, n, ifo)
    params = {f"recalib_{k}_{ifo}_{i}": rng.normal(0, 0.1) for k in ("amplitude", "phase") for i in range(n)}
    return model, params


class TestCalibrationFactor(unittest.TestCase):
    def test_factor_matches_apply_calibration(self):
        model, params = spline()
        series = FrequencySeries(np.ones(2049, dtype=complex), delta_f=0.5)
        adjusted = model.map_to_adjust(series, **params)
        fac = model.map_to_factor(series.sample_frequencies.numpy(), **params)
        np.testing.assert_allclose(adjusted.numpy(), fac, rtol=1e-13)

    def test_factor_at_arbitrary_frequencies(self):
        model, params = spline()
        f = np.geomspace(20.0, 1024.0, 37)
        fac = model.map_to_factor(f, **params)
        self.assertEqual(fac.shape, f.shape)
        self.assertTrue(np.iscomplexobj(fac))


class _Rel:
    """Just what Relative.recalibrate needs."""
    recalibrate = Relative.recalibrate

    def __init__(self, recalibration, fedges):
        self.recalibration = recalibration
        self.fedges = fedges


class TestRelativeRecalibrate(unittest.TestCase):
    def setUp(self):
        self.f = np.geomspace(20.0, 1024.0, 50)
        self.hp = np.exp(1j * self.f / 10.0)
        self.hc = 1j * self.hp
        self.h1, self.p1 = spline("h1", seed=1)
        self.l1, self.p2 = spline("l1", seed=2)
        self.params = dict(self.p1, **self.p2)

    def test_no_model_is_unchanged(self):
        wfs = {"H1": (self.hp, self.hc)}
        self.assertIs(_Rel(None, {"H1": self.f}).recalibrate(wfs, self.params), wfs)

    def test_each_detector_gets_its_own_factor(self):
        shared = (self.hp, self.hc)               # two detectors sharing one bin layout
        rel = _Rel({"H1": self.h1, "L1": self.l1}, {"H1": self.f, "L1": self.f})
        out = rel.recalibrate({"H1": shared, "L1": shared}, self.params)
        for ifo, model in (("H1", self.h1), ("L1", self.l1)):
            fac = model.map_to_factor(self.f, **self.params)
            np.testing.assert_allclose(out[ifo][0], self.hp * fac)
            np.testing.assert_allclose(out[ifo][1], self.hc * fac)
        np.testing.assert_array_equal(shared[0], np.exp(1j * self.f / 10.0))   # not modified in place

    def test_projected_waveform(self):
        rel = _Rel({"H1": self.h1}, {"H1": self.f})
        out = rel.recalibrate({"H1": self.hp}, self.params)
        np.testing.assert_allclose(out["H1"], self.hp * self.h1.map_to_factor(self.f, **self.params))


if __name__ == "__main__":
    suite = unittest.TestSuite()
    for case in (TestCalibrationFactor, TestRelativeRecalibrate):
        suite.addTest(unittest.TestLoader().loadTestsFromTestCase(case))
    results = unittest.TextTestRunner(verbosity=2).run(suite)
    simple_exit(results)
