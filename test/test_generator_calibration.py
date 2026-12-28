"""Tests that each detector's template gets its own calibration correction, and only it."""
import unittest

import numpy as np
from utils import simple_exit

from pycbc.strain.calibration import CubicSpline
from pycbc.waveform import generator

DETS = ("H1", "L1", "V1")
STATIC = dict(approximant="IMRPhenomD", f_lower=20.0, mass1=30.0, mass2=25.0, distance=400.0,
              inclination=0.4, coa_phase=0.3, delta_f=1 / 16, f_final=1024.0)


class TestNoRespGeneratorCalibration(unittest.TestCase):
    """FDomainDetFrameTwoPolNoRespGenerator, which the marginalized_time model uses."""

    def test_each_detector_its_own_correction(self):
        rng = np.random.default_rng(2)
        cal = {d: CubicSpline(20, 1024, 10, d.lower()) for d in DETS}
        params = {f"recalib_{k}_{d.lower()}_{i}": rng.normal(0, 0.1)
                  for d in DETS for k in ("amplitude", "phase") for i in range(10)}
        cls = generator.FDomainDetFrameTwoPolNoRespGenerator
        plain = cls(generator.FDomainCBCGenerator, 0.0, detectors=list(DETS), variable_args=["tc"], **STATIC)
        calib = cls(generator.FDomainCBCGenerator, 0.0, detectors=list(DETS), variable_args=["tc", *params],
                    recalib=cal, **STATIC)
        h0, h1 = plain.generate(tc=0.0), calib.generate(tc=0.0, **params)
        for d in DETS:
            for pol in (0, 1):
                # this detector's correction, applied once to the uncalibrated polarization
                expected = cal[d].map_to_adjust(h0[d][pol], **params).numpy()
                np.testing.assert_allclose(h1[d][pol].numpy(), expected, rtol=1e-12, atol=0)


if __name__ == "__main__":
    suite = unittest.TestSuite()
    suite.addTest(unittest.TestLoader().loadTestsFromTestCase(TestNoRespGeneratorCalibration))
    results = unittest.TextTestRunner(verbosity=2).run(suite)
    simple_exit(results)
