# Copyright (C) 2026  Alex Nitz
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
Tests of the distance marginalization and its interpolant.

The interpolant has to answer what it interpolates; outside the range it
covers the value is dropped to zero, which biases the result, so the run
has to say so; and a single point has to come back recognizable as one,
or the caller marginalizes it a second time over nothing.
"""

import logging
import unittest

import numpy as np
from scipy.special import i0
from utils import simple_exit

from pycbc.inference.models.tools import (
    marginalize_likelihood,
    setup_distance_marg_interpolant,
)

# a stand-in for dist_ref/dist_locs and its weights; the interpolant does
# not care where the distance grid came from
SAMPLES = 500
RESCALE = np.linspace(1.0, 0.2, SAMPLES)
DIST_MARG = (RESCALE, np.ones(SAMPLES) / SAMPLES)
# narrow enough that a small grid resolves it, so the test measures the
# evaluation rather than the density
SNR_RANGE = (5, 15)
DENSITY = (100, 100)
VSAMPLES = 1000
# modest enough that the reference below can be summed without logsumexp
# and the Bessel function taken without its exponential scaling
PLAIN = [(30.0, 100.0), (40.0, 200.0), (25.0, 60.0), (60.0, 400.0), (35.0, 90.0)]


def integrate_over_distance(sh, hh, phase):
    """
    The marginalization written out, borrowing nothing from the module.

    Amplitude goes as inverse distance, so at rescaling r the inner
    products are r*sh and r**2*hh, and marginalizing is the weighted mean
    of the likelihood ratio over the grid. Marginalizing the phase too
    replaces exp(r*sh) with the modified Bessel function.
    """
    r = RESCALE
    if phase:
        lr = i0(r * abs(sh)) * np.exp(-0.5 * r * r * hh)
    else:
        lr = np.exp(r * sh.real - 0.5 * r * r * hh)
    return float(np.log((DIST_MARG[1] * lr).sum()))


class TestMargDistanceInterp(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # staticmethod, or looking it up on an instance would bind it and
        # pass the test case in as the first inner product
        cls.interp = staticmethod(
            setup_distance_marg_interpolant(
                DIST_MARG, phase=True, snr_range=SNR_RANGE, density=DENSITY
            )
        )
        smin, smax = RESCALE.min(), RESCALE.max()
        lo = SNR_RANGE[0] ** 2.0 / smax
        hi = SNR_RANGE[1] ** 2.0 / smin
        np.random.seed(11)
        # inside the grid, which is where the wrapper returns a number
        cls.sh = np.exp(np.random.uniform(np.log(lo * 1.2), np.log(hi * 0.8), 200))
        cls.hh = np.exp(
            np.random.uniform(np.log(lo / smax * 1.2), np.log(hi / smin * 0.8), 200)
        )
        cls.truth = np.array(
            [
                marginalize_likelihood(a, b, distance=DIST_MARG, phase=True)
                for a, b in zip(cls.sh, cls.hh, strict=True)
            ]
        )
        cls.nophase = staticmethod(
            setup_distance_marg_interpolant(
                DIST_MARG, phase=False, snr_range=SNR_RANGE, density=DENSITY
            )
        )

    def test_the_marginalization_is_the_integral_it_claims(self):
        """
        Anchor both routes to an independently written integral.

        Every other test here uses marginalize_likelihood as its
        reference, which is the same module: were the brute force path
        wrong, they would agree and both be wrong.
        """
        for sh, hh in PLAIN:
            for phase in (True, False):
                want = integrate_over_distance(np.complex128(sh), hh, phase)
                brute = marginalize_likelihood(
                    np.complex128(sh), hh, distance=DIST_MARG, phase=phase
                )
                self.assertAlmostEqual(
                    brute,
                    want,
                    places=10,
                    msg=f"brute force distance marginalization is {brute}, the "
                    f"integral is {want} (sh={sh} hh={hh} phase={phase})",
                )
                interp = self.interp if phase else self.nophase
                self.assertLess(
                    abs(interp(sh, hh) - want),
                    0.01,
                    f"the interpolant is {interp(sh, hh)}, the integral is {want} "
                    f"(sh={sh} hh={hh} phase={phase})",
                )

    def test_it_still_stands_in_for_the_integral(self):
        """
        A tenth of a nat is far inside what a 100x100 grid resolves and
        far outside what a wrong index would move it by.
        """
        worst = np.abs(self.interp(self.sh, self.hh) - self.truth).max()
        self.assertLess(worst, 0.1, f"off the marginalized likelihood by {worst} nats")

    def test_it_is_as_good_at_the_edge_of_its_range(self):
        """
        The edge of the range is where a posterior near it samples.

        The points here are within one grid cell of its four sides, which
        the spline's boundary condition reaches unless the table extends
        past the range.
        """
        smin, smax = RESCALE.min(), RESCALE.max()
        sh = np.geomspace(
            SNR_RANGE[0] ** 2 / smax, SNR_RANGE[1] ** 2 / smin, DENSITY[0]
        )
        hh = np.geomspace(
            SNR_RANGE[0] ** 2 / smax**2, SNR_RANGE[1] ** 2 / smin**2, DENSITY[1]
        )
        rng = np.random.RandomState(12)
        a = np.exp(rng.uniform(np.log(sh[0]), np.log(sh[-1]), 50))
        b = np.exp(rng.uniform(np.log(hh[0]), np.log(hh[-1]), 50))
        u = rng.uniform(0.0, 1.0, 50)
        points = [
            (sh[0] * (sh[1] / sh[0]) ** u, b),
            (sh[-1] / (sh[1] / sh[0]) ** u, b),
            (a, hh[0] * (hh[1] / hh[0]) ** u),
            (a, hh[-1] / (hh[1] / hh[0]) ** u),
        ]
        for x, y in points:
            truth = np.array(
                [
                    marginalize_likelihood(p, q, distance=DIST_MARG, phase=True)
                    for p, q in zip(x, y, strict=True)
                ]
            )
            worst = np.abs(self.interp(x, y) - truth).max()
            self.assertLess(worst, 0.1, f"off by {worst} nats next to the edge")

    def test_a_single_point_is_not_marginalized_a_second_time(self):
        """
        A single point has nothing to marginalize over.

        marginalize_likelihood asks whether its input is a float to tell a
        point from a vector of drawn ones; given a length-one array it
        folds the value through the weight and the likelihood comes out
        low by exactly log(marginalize_vector_samples).
        """
        one = self.interp(float(self.sh[0]), float(self.hh[0]))
        self.assertIsInstance(one, float)
        # numpy.asarray(5.0) is one point too, and is not a float. The
        # type is the assertion: a length-one array compares equal to the
        # float it holds, so only assertIsInstance catches this one.
        zerod = self.interp(np.asarray(self.sh[0]), np.asarray(self.hh[0]))
        self.assertIsInstance(zerod, float)
        self.assertEqual(one, zerod)
        self.assertEqual(
            marginalize_likelihood(
                float(self.sh[0]),
                float(self.hh[0]),
                logw=-np.log(VSAMPLES),
                interpolator=self.interp,
                distance=True,
                phase=True,
            ),
            one,
        )
        # an array query comes back as one value per point, and a single
        # point has to be the value the array route gives for it -- the
        # scalar case is a different return, not a different calculation
        many = self.interp(self.sh[:3], self.hh[:3])
        self.assertEqual(np.shape(many), (3,))
        self.assertEqual(one, many[0])

    def test_out_of_range_is_minus_inf_and_said_once(self):
        """
        The warning must not change the value: still -inf out of range.

        On its own interpolant, since it is said once and any other test
        that leaves the grid spends it.
        """
        interp = setup_distance_marg_interpolant(
            DIST_MARG, phase=True, snr_range=SNR_RANGE, density=(20, 20)
        )
        with self.assertNoLogs(level="WARNING"):
            interp(float(self.sh[0]), float(self.hh[0]))

        with self.assertLogs(level="WARNING") as caught:
            self.assertEqual(interp(1e9, 1e12), -np.inf)
            v = interp(np.array([self.sh[0], 1e9]), np.array([self.hh[0], 1e12]))
        # exactly one warning despite two excursions
        self.assertEqual(len(caught.records), 1)
        self.assertIn("snr_range", caught.records[0].getMessage())
        self.assertTrue(np.isfinite(v[0]))
        self.assertEqual(v[1], -np.inf)

    def test_a_negative_inner_product_is_not_a_nan(self):
        """
        Sh keeps its sign when the phase is not marginalized over.

        The index is the log of the inner product, so a negative one has
        to be clipped before the log, not after, or it is a nan the bounds
        mask never overwrites.
        """
        logging.disable(logging.CRITICAL)
        try:
            # raise rather than warn, so taking the log of a negative fails
            # here even though the bounds mask would overwrite the nan
            with np.errstate(invalid="raise"):
                v = self.nophase(np.full(5, -50.0), np.full(5, 100.0))
        finally:
            logging.disable(logging.NOTSET)
        self.assertFalse(np.isnan(v).any())
        self.assertTrue(np.all(v == -np.inf))


suite = unittest.TestSuite()
suite.addTest(unittest.TestLoader().loadTestsFromTestCase(TestMargDistanceInterp))

if __name__ == "__main__":
    results = unittest.TextTestRunner(verbosity=2).run(suite)
    simple_exit(results)
