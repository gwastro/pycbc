# Copyright (C) 2012  Alex Nitz, Josh Willis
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

#
# =============================================================================
#
#                                   Preamble
#
# =============================================================================
#
"""
These are the unittests for the pycbc.filter.matchedfilter module
"""

import unittest
from math import sqrt

import numpy
from utils import parse_args_all_schemes, simple_exit

from pycbc.filter import make_frequency_series, match, matched_filter, optimized_match
from pycbc.types import (
    Array,
    FrequencySeries,
    TimeSeries,
    complex64,
    float32,
    float64,
    zeros,
)

_scheme, _context = parse_args_all_schemes("Matched Filter")


class TestMatchedFilter(unittest.TestCase):
    def setUp(self, *args):
        self.context = _context
        self.scheme = _scheme
        # Use sine wave as test signal
        data = numpy.sin(numpy.arange(0, 100, 100 / (4096.0 * 64)))
        self.filt = TimeSeries(data, dtype=float32, delta_t=1.0 / 4096)
        self.filt2 = self.filt * 1
        self.filt2[0 : int(len(self.filt2) / 2)].fill(0)
        self.filt_offset = TimeSeries(
            numpy.roll(data, 4096 * 32), dtype=float32, delta_t=1.0 / 4096
        )

        self.filtD = TimeSeries(data, dtype=float64, delta_t=1.0 / 4096)
        self.filt2D = self.filtD * 1
        self.filt2D[0 : int(len(self.filt2D) / 2)].fill(0)
        self.filt_offsetD = TimeSeries(
            numpy.roll(data, 4096 * 32), dtype=float64, delta_t=1.0 / 4096
        )

        self.filt_short = TimeSeries([0, 1, 2, 3, 4], dtype=float32, delta_t=1.0 / 4096)

        self.filt_highres = TimeSeries(data, dtype=float, delta_t=1.0 / 4096)
        frequency_series = make_frequency_series(self.filt_highres)

        # the number is 2pi*delta_t*(5+1/2), which is where the standard
        # SNR interpolation does the worst
        # the .3j phase is added to test the phase retrieval
        phase = numpy.exp(
            -0.008436894333371026j * frequency_series.sample_frequencies - 0.3j
        )
        self.filt_offset_subsample = frequency_series * phase

        self.psd = FrequencySeries(
            2 * numpy.ones_like(frequency_series), delta_f=frequency_series.delta_f
        )

    def test_correlate(self):
        from pycbc.filter.matchedfilter import correlate

        with self.context:
            a = Array([1j], dtype=complex64)
            b = Array([1j], dtype=complex64)
            c = zeros(1, dtype=complex64)
            correlate(a, b, c)
            self.assertEqual(1, c[0])

    def test_ave_snr_noise(self):
        with self.context:
            # Test that the average snr in noise is 2
            from numpy.random import normal

            noise = normal(0.0, 2, 4096 * 64)
            nplus = TimeSeries(noise, dtype=float32, delta_t=1.0 / 4096)
            ntilde = make_frequency_series(nplus) / nplus.delta_t
            # Calculate a Faux psd for normalization, replace with better algorithm
            psd = (ntilde).squared_norm() / float(len(nplus)) * nplus.delta_t * 2.0

            snr = matched_filter(self.filt, nplus, psd=psd)

            ave = snr.squared_norm().sum() / len(snr)
            self.assertAlmostEqual(2, ave, places=5)

            noise = normal(0.0, 2, 4096 * 64)
            nplus = TimeSeries(noise, dtype=float64, delta_t=1.0 / 4096)
            ntilde = make_frequency_series(nplus) / nplus.delta_t
            # Calculate a Faux psd for normalization, replace with better algorithm
            psd = (ntilde).squared_norm() / float(len(nplus)) * nplus.delta_t * 2.0

            snr = matched_filter(self.filtD, nplus, psd=psd)
            ave = snr.squared_norm().sum() / len(snr)
            self.assertAlmostEqual(2, ave, places=5)

    def test_perfect_match(self):
        with self.context:
            o, i = match(self.filt, self.filt)
            self.assertAlmostEqual(1, o, places=4)
            self.assertEqual(0, i)
            o, i = match(self.filtD, self.filtD)
            self.assertAlmostEqual(1, o, places=4)
            self.assertEqual(0, i)
            o, i = match(self.filt, self.filt, subsample_interpolation=True)
            self.assertAlmostEqual(1, o, places=4)
            self.assertAlmostEqual(0, i, places=1)
            o, i = match(self.filtD, self.filtD, subsample_interpolation=True)
            self.assertAlmostEqual(1, o, places=4)
            self.assertAlmostEqual(0, i, places=1)

    def test_perfect_match_offset(self):
        with self.context:
            o, i = match(self.filt, self.filt_offset)
            self.assertAlmostEqual(1, o, places=4)
            self.assertEqual(4096 * 32, i)

            o, i = match(self.filtD, self.filt_offsetD)
            self.assertAlmostEqual(1, o, places=4)
            self.assertEqual(4096 * 32, i)

            o, i = match(self.filt, self.filt_offset, subsample_interpolation=True)
            self.assertAlmostEqual(1, o, places=4)
            self.assertAlmostEqual(4096 * 32, i, places=1)

            o, i = match(self.filtD, self.filt_offsetD, subsample_interpolation=True)
            self.assertAlmostEqual(1, o, places=4)
            self.assertAlmostEqual(4096 * 32, i, places=1)

    def test_perfect_match_subsample_offset(self):
        with self.context:
            o, i, ph = optimized_match(
                self.filt_highres, self.filt_offset_subsample, return_phase=True
            )
            self._check_accuracy_subsample_offset(o, i, ph)

            # but the standard implementation is not correct
            # even when checked to a much lower degree of accuracy:
            # the following tests are just a sanity check,
            # they can be removed

            o2, _ = match(self.filt_highres, self.filt_offset_subsample)
            self.assertNotAlmostEqual(1.0, o2, places=7)

            o3, _ = match(
                self.filt_highres,
                self.filt_offset_subsample,
                subsample_interpolation=True,
            )
            self.assertNotAlmostEqual(1.0, o3, places=7)

    def test_perfect_match_subsample_offset_bandlimited(self):
        with self.context:
            o, i, ph = optimized_match(
                self.filt_highres,
                self.filt_offset_subsample,
                return_phase=True,
                low_frequency_cutoff=20.0,
                high_frequency_cutoff=1500.0,
            )
            self._check_accuracy_subsample_offset(o, i, ph)

    def test_perfect_match_subsample_offset_with_psd(self):
        with self.context:
            o, i, ph = optimized_match(
                self.filt_highres,
                self.filt_offset_subsample,
                return_phase=True,
                psd=self.psd,
            )
            self._check_accuracy_subsample_offset(o, i, ph)

    def test_optimized_match_finds_highest_peak(self):
        # Broadband signals correlate with several peaks of similar height, so
        # the highest is often not the one next to the largest sample.
        tlen, over = 512, 64
        k = numpy.arange(1, tlen // 2)
        rng = numpy.random.default_rng(5144)
        num_other_peak = 0
        with self.context:
            for _ in range(100):
                x, y = [1, 1j] @ rng.normal(size=(2, 2, tlen // 2 + 1))
                a, b = (FrequencySeries(z, delta_f=1.0) for z in (x, y))
                o, i, ph = optimized_match(a, b, return_phase=True)

                integrand = x[k].conj() * y[k]
                integrand /= numpy.linalg.norm(x[k]) * numpy.linalg.norm(y[k])

                def overlap_at(shift, integrand=integrand):
                    offset = numpy.exp(2j * numpy.pi * k * shift / tlen)
                    return numpy.sum(integrand * offset)

                # the shift and the phase are the ones that give the match
                rotated = overlap_at(i) * numpy.exp(1j * ph)
                self.assertAlmostEqual(o, rotated, places=12)

                # it is a peak, and none is higher
                self.assertGreater(o, abs(overlap_at(i - 1e-4)))
                self.assertGreater(o, abs(overlap_at(i + 1e-4)))
                padded = numpy.zeros(over * tlen, dtype=complex)
                padded[k] = integrand
                fine = abs(numpy.fft.ifft(padded, norm="forward"))
                self.assertGreaterEqual(o, fine.max() - 1e-12)

                # so it is not below the match at whole samples
                m, max_id = match(a, b)
                self.assertGreaterEqual(o, m - 1e-12)
                distance = abs((i - max_id + tlen / 2) % tlen - tlen / 2)
                num_other_peak += distance > 1
        # check that the signals do exercise this
        self.assertGreater(num_other_peak, 0)

    def _check_accuracy_subsample_offset(self, o, i, ph):
        self.assertAlmostEqual(1.0, o, places=10)
        self.assertAlmostEqual(5 + 1 / 2, i, places=4)
        self.assertAlmostEqual(0.3, ph, places=4)

    def test_imperfect_match(self):
        with self.context:
            o, i = match(self.filt, self.filt2)
            self.assertAlmostEqual(sqrt(0.5), o, places=3)

            o, i = match(self.filtD, self.filt2D)
            self.assertAlmostEqual(sqrt(0.5), o, places=3)

            o, i = match(self.filt, self.filt2, subsample_interpolation=True)
            self.assertAlmostEqual(sqrt(0.5), o, places=3)

            o, i = match(self.filtD, self.filt2D, subsample_interpolation=True)
            self.assertAlmostEqual(sqrt(0.5), o, places=3)
            self.assertAlmostEqual(132327.27060, i, places=2)

    def test_errors(self):
        with self.context:
            # Check that an incompatible data and filter produce an error
            self.assertRaises(ValueError, match, self.filt, self.filt[0:5])

            # Check that an incompatible psd produces an error
            self.assertRaises(TypeError, match, self.filt, self.filt, psd=self.filt)
            psd = FrequencySeries(zeros(len(self.filt) // 2 + 1), delta_f=100000)
            self.assertRaises(ValueError, match, self.filt, self.filt, psd=psd)

            # Check that only TimeSeries or FrequencySeries are accepted
            self.assertRaises(TypeError, match, zeros(10), zeros(10))

            self.assertRaises(
                ValueError, match, self.filt, self.filt[0 : len(self.filt) - 1]
            )


suite = unittest.TestSuite()
suite.addTest(unittest.TestLoader().loadTestsFromTestCase(TestMatchedFilter))

if __name__ == "__main__":
    results = unittest.TextTestRunner(verbosity=2).run(suite)
    simple_exit(results)
