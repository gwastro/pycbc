"""Tests that computing the calibration correction once, on the bins where the
template is non-zero, gives the same values as the full product."""
import unittest

import numpy as np
from scipy.interpolate import UnivariateSpline
from utils import simple_exit

from pycbc.strain import calibration
from pycbc.types import FrequencySeries
from pycbc.waveform import generator
from pycbc.waveform.generator import recalibrate_all

FMIN, FMAX, N = 20.0, 1024.0, 10


def node_params(seed, ifo="h1", sigma=0.1):
    rng = np.random.default_rng(seed)
    return {f"recalib_{k}_{ifo}_{i}": rng.normal(0, sigma)
            for k in ("amplitude", "phase") for i in range(N)}


def old_factor(params, f, ifo="h1"):
    """The correction as CubicSpline.apply_calibration computed it before."""
    x = np.logspace(np.log10(FMIN), np.log10(FMAX), N)
    amp = UnivariateSpline(x, [params[f"recalib_amplitude_{ifo}_{i}"] for i in range(N)])(f)
    phase = UnivariateSpline(x, [params[f"recalib_phase_{ifo}_{i}"] for i in range(N)])(f)
    return (1.0 + amp) * (2.0 + 1j * phase) / (2.0 - 1j * phase)


class TestApplyOnce(unittest.TestCase):
    def setUp(self):
        self.params = node_params(seed=9)
        rng = np.random.default_rng(5)
        n, df = 24577, 1 / 12
        self.f = np.arange(n) * df
        band = (self.f >= 20) & (self.f <= 900)
        self.hp = FrequencySeries(np.where(band, rng.normal(size=n) + 1j * rng.normal(size=n), 0), delta_f=df)
        self.hc = FrequencySeries(np.where(band, rng.normal(size=n) + 1j * rng.normal(size=n), 0), delta_f=df)
        self.model = calibration.CubicSpline(FMIN, FMAX, N, "h1")

    def test_same_values_as_the_full_product(self):
        full = old_factor(self.params, self.hp.sample_frequencies.numpy())
        one = self.model.map_to_adjust(self.hp, **self.params)
        both = self.model.map_to_adjust_all([self.hp, self.hc], **self.params)
        # equal to rounding: numpy's complex multiply can round the last bit
        # differently with memory alignment
        np.testing.assert_allclose(one.numpy(), self.hp.numpy() * full, rtol=1e-14, atol=0)
        np.testing.assert_allclose(both[0].numpy(), self.hp.numpy() * full, rtol=1e-14, atol=0)
        np.testing.assert_allclose(both[1].numpy(), self.hc.numpy() * full, rtol=1e-14, atol=0)
        self.assertEqual(both[0].delta_f, self.hp.delta_f)
        self.assertEqual(both[0].epoch, self.hp.epoch)

    def test_inputs_untouched_zero_and_real_series(self):
        before = self.hp.numpy().copy()
        self.model.map_to_adjust_all([self.hp, self.hc], **self.params)
        np.testing.assert_array_equal(self.hp.numpy(), before)
        zero = FrequencySeries(np.zeros(100, dtype=complex), delta_f=1.0)
        np.testing.assert_array_equal(self.model.map_to_adjust(zero, **self.params).numpy(), zero.numpy())
        real = FrequencySeries(np.linspace(0, 2048, 100) ** 2, delta_f=2048 / 99)
        out = self.model.map_to_adjust(real, **self.params)
        self.assertTrue(np.iscomplexobj(out.numpy()))
        np.testing.assert_allclose(out.numpy(), real.numpy() * old_factor(self.params, real.sample_frequencies.numpy()),
                                   rtol=1e-14, atol=0)

    def test_other_grid_and_models_without_their_own(self):
        other = FrequencySeries(self.hp.numpy()[:1000], delta_f=self.hp.delta_f)
        out = self.model.map_to_adjust_all([self.hp, other], **self.params)
        np.testing.assert_allclose(out[1].numpy(), self.model.map_to_adjust(other, **self.params).numpy(),
                                   rtol=1e-14, atol=0)

        class Scale(calibration.Recalibrate):
            name = "scale"

            def apply_calibration(self, strain):
                return strain * 2.0

        out = Scale("h1").map_to_adjust_all([self.hp, self.hc], **self.params)
        np.testing.assert_array_equal(out[1].numpy(), 2.0 * self.hc.numpy())


class TestGeneratorHelper(unittest.TestCase):
    def test_models_with_and_without_map_to_adjust_all(self):
        params = node_params(seed=4)
        n, df = 4097, 1 / 4
        f = np.arange(n) * df
        hp = FrequencySeries(np.where(f >= 20, 1.0 + 0.5j, 0), delta_f=df)
        hc = FrequencySeries(np.where(f >= 20, 0.3 - 1.0j, 0), delta_f=df)
        model = calibration.CubicSpline(FMIN, FMAX, N, "h1")
        out = recalibrate_all(model, [hp, hc], params)
        for got, h in zip(out, (hp, hc)):
            np.testing.assert_allclose(got.numpy(), h.numpy() * old_factor(params, f), rtol=1e-14, atol=0)

        class OnlyMapToAdjust:
            def map_to_adjust(self, strain, **kwargs):
                return strain * 3.0

        out = recalibrate_all(OnlyMapToAdjust(), [hp, hc], params)
        np.testing.assert_array_equal(out[0].numpy(), 3.0 * hp.numpy())
        np.testing.assert_array_equal(out[1].numpy(), 3.0 * hc.numpy())


class TestTwoPolGenerator(unittest.TestCase):
    """FDomainDetFrameTwoPolGenerator: each detector's polarizations get its own correction."""

    def test_each_detector_its_own_correction(self):
        dets = ("H1", "L1", "V1")
        static = dict(approximant="IMRPhenomD", f_lower=20.0, mass1=30.0, mass2=25.0, distance=400.0,
                      inclination=0.4, coa_phase=0.3, delta_f=1 / 16, f_final=1024.0)
        location = dict(tc=0.0, ra=1.0, dec=-0.3)
        params = {}
        for i, d in enumerate(dets):
            params.update(node_params(seed=20 + i, ifo=d.lower()))
        cal = {d: calibration.CubicSpline(FMIN, FMAX, N, d.lower()) for d in dets}
        cls = generator.FDomainDetFrameTwoPolGenerator
        plain = cls(generator.FDomainCBCGenerator, 0.0, detectors=list(dets), variable_args=list(location),
                    **static)
        calib = cls(generator.FDomainCBCGenerator, 0.0, detectors=list(dets),
                    variable_args=[*location, *params], recalib=cal, **static)
        h0, h1 = plain.generate(**location), calib.generate(**location, **params)
        f = h0["H1"][0].sample_frequencies.numpy()
        for d in dets:
            fac = old_factor(params, f, ifo=d.lower())
            for pol in (0, 1):
                np.testing.assert_allclose(h1[d][pol].numpy(), h0[d][pol].numpy() * fac, rtol=1e-12, atol=0)


if __name__ == "__main__":
    suite = unittest.TestSuite()
    for case in (TestApplyOnce, TestGeneratorHelper, TestTwoPolGenerator):
        suite.addTest(unittest.TestLoader().loadTestsFromTestCase(case))
    results = unittest.TextTestRunner(verbosity=2).run(suite)
    simple_exit(results)
