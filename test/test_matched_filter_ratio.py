# Copyright (C) 2026 Alex Nitz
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
"""Unit tests for hierarchical ratio/FIR matched filtering and follow-up."""

import os
import tempfile
import unittest

import h5py
import numpy as np

import pycbc
import pycbc.psd
from pycbc.filter import sigma
from pycbc.filter.matched_filter_ratio import MatchedFilterRatioControl
from pycbc.types import FrequencySeries, TimeSeries
from pycbc.vetoes.autochisq import SingleDetAutoChisq
from pycbc.vetoes.chain import SignalConsistencyChain
from pycbc.vetoes.chisq import SingleDetPowerChisq
from pycbc.vetoes.sgchisq import SingleDetSGChisq
from pycbc.waveform import compress, get_fd_waveform
from pycbc.waveform.bank import RatioFilterBank, TemplateBank

try:
    import matchedfilter  # noqa: F401

    HAS_MATCHEDFILTER = True
except ImportError:
    HAS_MATCHEDFILTER = False


def _make_synthetic_fir_bank(path, num_levels=2, sample_rate=2048.0, seg_len=64.0):
    """Write a minimal synthetic N-level RatioFilterBank HDF5 file and return
    ``(htilde, delta_f, flen, f_low)``.
    """
    n_samples = round(sample_rate * seg_len)
    flen = n_samples // 2 + 1
    delta_f = 1.0 / seg_len
    f_low = 30.0

    hp, _ = get_fd_waveform(
        approximant="TaylorF2",
        mass1=1.4,
        mass2=1.4,
        delta_f=delta_f,
        f_lower=f_low,
        f_final=sample_rate / 2.0,
    )
    htilde = FrequencySeries(np.zeros(flen, dtype=np.complex64), delta_f=delta_f)
    m = min(len(hp), flen)
    htilde[:m] = (hp[:m] * pycbc.DYN_RANGE_FAC).astype(np.complex64)

    with h5py.File(path, "w") as f:
        f.create_dataset("mass1", data=np.array([1.4, 1.4], dtype=np.float64))
        f.create_dataset("mass2", data=np.array([1.4, 1.4], dtype=np.float64))
        f.create_dataset("spin1z", data=np.array([0.0, 0.0], dtype=np.float64))
        f.create_dataset("spin2z", data=np.array([0.0, 0.0], dtype=np.float64))
        f.create_dataset("f_lower", data=np.array([f_low, f_low], dtype=np.float64))
        f.create_dataset(
            "f_final",
            data=np.array([sample_rate / 2.0, sample_rate / 2.0], dtype=np.float64),
        )
        f.create_dataset("template_hash", data=np.array([1001, 1002], dtype=np.int64))
        f.create_dataset(
            "approximant", data=np.array([b"TaylorF2", b"TaylorF2"], dtype="S16")
        )

        fir_grp = f.create_group("fir_data")
        fir_grp.attrs["num_levels"] = int(num_levels)
        fir_grp.attrs["sample_rate"] = float(sample_rate)

        # Level 1: two leaf impulse filters in the same group (slightly different gain)
        lvl1 = fir_grp.create_group("level_1")
        g1 = lvl1.create_group("0")
        taps1 = np.zeros((2, 33), dtype=np.complex64)
        taps1[0, 16] = 2.0 * sample_rate + 0.0j
        taps1[1, 16] = 1.9 * sample_rate + 0.0j
        g1.create_dataset("taps", data=taps1)
        g1.create_dataset("actual_tap_count", data=np.array([33, 33], dtype=np.int32))
        g1.create_dataset("fine_bank_index", data=np.array([0, 1], dtype=np.int64))
        g1.create_dataset("sample_shift", data=np.array([2, 2], dtype=np.int64))
        g1.create_dataset(
            "sigmas", data=np.array([[1.0, 1.5], [1.0, 1.5]], dtype=np.float64)
        )

        # Higher levels: unit impulse filters
        for lvl in range(2, num_levels + 1):
            g = fir_grp.create_group(f"level_{lvl}").create_group("0")
            taps_u = np.zeros((1, 17), dtype=np.float32)
            taps_u[0, 8] = 1.0
            g.create_dataset("taps", data=taps_u)
            g.create_dataset("actual_tap_count", data=np.array([17], dtype=np.int32))
            g.create_dataset("fine_bank_index", data=np.array([0], dtype=np.int64))
            g.create_dataset("sample_shift", data=np.array([3], dtype=np.int64))
            g.create_dataset("sigmas", data=np.array([[1.0, 2.0]], dtype=np.float64))

        # Compress and store the top-level reference waveform
        top_lvl = fir_grp[f"level_{num_levels}"]
        kmax = int(np.nonzero(abs(htilde.numpy()))[0][-1])
        hc = compress.compress_waveform(
            htilde,
            np.array([f_low, kmax * delta_f], float),
            1e-3,
            "inline_quadratic",
            "single",
            psd=None,
        )
        hc.write_to_hdf(top_lvl, "0")

    return htilde, delta_f, flen, f_low


class TestMatchedFilterRatio(unittest.TestCase):
    @unittest.skipUnless(HAS_MATCHEDFILTER, "matchedfilter is not installed")
    def test_hierarchical_search_and_followup(self):
        sample_rate = 2048.0
        seg_len = 64.0
        n_samples = round(sample_rate * seg_len)
        t_inj = 32.5

        with tempfile.TemporaryDirectory() as tmpdir:
            bank_path = os.path.join(tmpdir, "bank.hdf")
            htilde, delta_f, flen, f_low = _make_synthetic_fir_bank(
                bank_path, num_levels=2, sample_rate=sample_rate, seg_len=seg_len
            )
            bank = RatioFilterBank(
                bank_path,
                filter_length=flen,
                delta_f=delta_f,
                dtype=np.complex64,
                low_frequency_cutoff=f_low,
            )

            # Verify multi-level shift and sigma accumulation on RatioFilterBank
            np.testing.assert_allclose(
                bank.sigma_rescale([0, 1]), [3.0, 3.0], rtol=1e-6
            )
            _, _, _, shifts = bank.get_firs(0, level=1, return_shifts=True)
            np.testing.assert_array_equal(shifts, [5, 5])

            # Build colored noise + injected signal (SNR 15 in H1, SNR 4.5 in L1)
            psd = (
                pycbc.psd.aLIGOZeroDetHighPower(flen, delta_f, f_low)
                * (pycbc.DYN_RANGE_FAC**2)
            ).astype(np.float32)
            phase = np.exp(-2j * np.pi * np.arange(flen) * delta_f * t_inj).astype(
                np.complex64
            )
            sig_unit = htilde / float(
                sigma(htilde, psd=psd, low_frequency_cutoff=f_low)
            )

            rng = np.random.default_rng(42)
            segments = {}
            for ifo, snr_inj in (("H1", 15.0), ("L1", 4.5)):
                noise_fd = TimeSeries(
                    rng.standard_normal(n_samples).astype(np.float32),
                    delta_t=1.0 / sample_rate,
                ).to_frequencyseries()
                w_fd = noise_fd.numpy() / np.sqrt(n_samples * sample_rate / 2.0)
                stilde = FrequencySeries(
                    (
                        w_fd * np.sqrt(np.maximum(psd.numpy(), 0.0))
                        + snr_inj * sig_unit.numpy() * phase
                    ).astype(np.complex64),
                    delta_f=delta_f,
                    epoch=1000.0,
                )
                stilde[0] = 0.0
                stilde[len(stilde) - 1] = 0.0
                stilde.psd = psd
                stilde.analyze = slice(4096, n_samples - 4096)
                stilde.cumulative_index = 4096
                segments[ifo] = [stilde]

            # 1. Primary + follow-up search with no follow-up SNR threshold,
            #    followup_keep_loudest=5, and a primary-only ':remove' step
            veto_chain = SignalConsistencyChain(
                SingleDetPowerChisq(num_bins=16),
                SingleDetAutoChisq(stride=2, num_points=10),
                SingleDetSGChisq(bank, "16", None, ["mtotal>1:20-15,20-30"]),
                steps=["power", "newsnr:5.5:lower:remove", "auto", "sg"],
                window=int(sample_rate),
            )
            control = MatchedFilterRatioControl(
                bank,
                segments,
                snr_threshold=6.0,
                high_frequency_cutoff=sample_rate * 0.45,
                cluster_window=1.0,
                followup_bin_width=0.1,
                followup_num_bins=20,
                followup_keep_loudest=5,
            )
            self.assertAlmostEqual(control.detector_time, 120.0)
            with self.assertLogs(
                "pycbc.filter.matched_filter_ratio", level="INFO"
            ) as cm:
                triggers, has_followup = control.run(veto_callback=veto_chain.values)
            self.assertTrue(
                any(
                    "round throughput:" in msg and "program throughput:" in msg
                    for msg in cm.output
                )
            )

            # Verify primary trigger in H1
            h1 = triggers["H1"]
            peak = int(np.argmax(np.abs(h1["snr"])))
            self.assertGreater(abs(h1["snr"][peak]), 12.0)
            self.assertAlmostEqual(
                h1["time_index"][peak] / sample_rate, t_inj, delta=0.01
            )
            self.assertLess(h1["chisq"][peak] / h1["chisq_dof"][peak], 2.5)

            # Verify secondary follow-up in L1 kept <= 5 sub-threshold bin peaks
            # despite newsnr:5.5:lower:remove, and evaluated L1's own correlation
            self.assertGreater(has_followup["L1"], 0)
            l1 = triggers["L1"]
            self.assertEqual(
                int(np.sum(l1["is_followup"])), 5 * int(np.sum(~h1["is_followup"]))
            )
            self.assertTrue(np.any(np.abs(l1["snr"][l1["is_followup"]]) < 5.5))
            l1_peak = int(np.argmax(np.abs(l1["snr"])))
            self.assertGreater(abs(l1["snr"][l1_peak]), 3.0)
            self.assertLess(l1["chisq"][l1_peak] / l1["chisq_dof"][l1_peak], 2.5)
            self.assertNotAlmostEqual(
                float(l1["chisq"][l1_peak]), float(h1["chisq"][peak]), places=3
            )

            # Verify both templates in the leaf group share the leader's chisq
            prim_mask = ~h1["is_followup"]
            self.assertEqual(set(h1["template_id"][prim_mask].tolist()), {0, 1})
            np.testing.assert_allclose(
                h1["chisq"][prim_mask], h1["chisq"][prim_mask][0]
            )

            # 2. Setting group_keep_loudest=1 keeps and follows up only the loudest
            top1_control = MatchedFilterRatioControl(
                bank,
                segments,
                snr_threshold=6.0,
                high_frequency_cutoff=sample_rate * 0.45,
                cluster_window=1.0,
                group_keep_loudest=1,
                followup_bin_width=0.1,
                followup_num_bins=20,
                followup_keep_loudest=5,
            )
            top1_trigs, top1_followup = top1_control.run(
                veto_callback=veto_chain.values
            )
            self.assertEqual(int(np.sum(~top1_trigs["H1"]["is_followup"])), 1)
            self.assertEqual(int(top1_trigs["H1"]["template_id"][0]), 0)
            self.assertEqual(top1_followup["L1"], 1)
            self.assertEqual(int(np.sum(top1_trigs["L1"]["is_followup"])), 5)

            # Verify ':remove' drops primary triggers failing the cut
            strict_chain = SignalConsistencyChain(
                SingleDetPowerChisq(num_bins=16),
                steps=["power", "newsnr:50.0:lower:remove"],
                window=int(sample_rate),
            )
            dropped, dropped_followup = control.run(veto_callback=strict_chain.values)
            self.assertEqual(len(dropped["H1"].get("snr", ())), 0)
            self.assertEqual(dropped_followup["L1"], 0)

            # 3. Follow-up window wider than segment bounds stays integer-bin aligned
            boundary_control = MatchedFilterRatioControl(
                bank,
                segments,
                snr_threshold=6.0,
                high_frequency_cutoff=sample_rate * 0.45,
                cluster_window=1.0,
                group_keep_loudest=1,
                followup_bin_width=0.1,
                followup_num_bins=800,
                followup_keep_loudest=5,
            )
            boundary_trigs, _ = boundary_control.run()
            b_l1 = boundary_trigs["L1"]
            b_peak = int(np.argmax(np.abs(b_l1["snr"])))
            self.assertAlmostEqual(
                b_l1["time_index"][b_peak] / sample_rate, t_inj, delta=0.01
            )
            self.assertAlmostEqual(
                abs(b_l1["snr"][b_peak]), abs(l1["snr"][l1_peak]), places=4
            )

            # 4. Omitting follow-up options runs only the primary search
            primary_only = MatchedFilterRatioControl(
                bank, segments, snr_threshold=6.0, cluster_window=1.0
            )
            _, no_followup = primary_only.run()
            self.assertEqual(no_followup["L1"], 0)
            bank.close_filehandler()

    @unittest.skipUnless(HAS_MATCHEDFILTER, "matchedfilter is not installed")
    def test_leaf_gates_are_calibrated_per_detector(self):
        """Each detector's leaf gates use a profile built from its own PSD."""
        sample_rate = 2048.0
        seg_len = 64.0
        n_samples = round(sample_rate * seg_len)
        t_inj = 32.0

        with tempfile.TemporaryDirectory() as tmpdir:
            bank_path = os.path.join(tmpdir, "bank.hdf")
            htilde, delta_f, flen, f_low = _make_synthetic_fir_bank(
                bank_path, num_levels=2, sample_rate=sample_rate, seg_len=seg_len
            )
            bank = RatioFilterBank(
                bank_path,
                filter_length=flen,
                delta_f=delta_f,
                dtype=np.complex64,
                low_frequency_cutoff=f_low,
            )

            # Two detectors with different noise spectra: L1 is tilted toward
            # better low-frequency sensitivity relative to H1
            freqs = np.arange(flen) * delta_f
            h1_psd = (
                pycbc.psd.aLIGOZeroDetHighPower(flen, delta_f, f_low)
                * (pycbc.DYN_RANGE_FAC**2)
            ).astype(np.float32)
            l1_psd = h1_psd * np.clip(freqs / 100.0, 0.1, 10.0).astype(np.float32)
            phase = np.exp(-2j * np.pi * freqs * t_inj).astype(np.complex64)

            # Build colored noise + an SNR 15 injection in each detector
            rng = np.random.default_rng(7)
            segments = {}
            for ifo, psd in (("H1", h1_psd), ("L1", l1_psd)):
                sig_unit = htilde / float(
                    sigma(htilde, psd=psd, low_frequency_cutoff=f_low)
                )
                noise_fd = TimeSeries(
                    rng.standard_normal(n_samples).astype(np.float32),
                    delta_t=1.0 / sample_rate,
                ).to_frequencyseries()
                w_fd = noise_fd.numpy() / np.sqrt(n_samples * sample_rate / 2.0)
                stilde = FrequencySeries(
                    (
                        w_fd * np.sqrt(np.maximum(psd.numpy(), 0.0))
                        + 15.0 * sig_unit.numpy() * phase
                    ).astype(np.complex64),
                    delta_f=delta_f,
                    epoch=1000.0,
                )
                stilde[0] = 0.0
                stilde[len(stilde) - 1] = 0.0
                stilde.psd = psd
                stilde.analyze = slice(4096, n_samples - 4096)
                stilde.cumulative_index = 4096
                segments[ifo] = [stilde]

            control = MatchedFilterRatioControl(
                bank,
                segments,
                snr_threshold=6.0,
                high_frequency_cutoff=sample_rate * 0.45,
                cluster_window=1.0,
            )
            triggers, _ = control.run_top(int(bank.top_indices[0]))

            # Verify each detector's profile is |h|^2 / S for its own PSD
            profiles = control.root.profile
            self.assertEqual(sorted(profiles), ["H1", "L1"])
            for ifo in ("H1", "L1"):
                profile, profile_delta_f = profiles[ifo]
                self.assertEqual(profile_delta_f, delta_f)
                good = segments[ifo][0].psd.numpy() > 0
                expected = np.zeros(flen)
                expected[good] = (
                    np.abs(control.top_template.numpy()[good]) ** 2
                    / segments[ifo][0].psd.numpy()[good]
                )
                np.testing.assert_allclose(profile, expected, rtol=1e-6)
            self.assertFalse(
                np.allclose(
                    profiles["H1"][0] / profiles["H1"][0].sum(),
                    profiles["L1"][0] / profiles["L1"][0].sum(),
                    rtol=0.05,
                )
            )

            # Verify the injection is recovered in both detectors
            for ifo in ("H1", "L1"):
                snr = np.abs(triggers[ifo]["snr"])
                peak = int(np.argmax(snr))
                self.assertGreater(snr[peak], 12.0)
                self.assertAlmostEqual(
                    triggers[ifo]["time_index"][peak] / sample_rate, t_inj, delta=0.01
                )
            bank.close_filehandler()

    @unittest.skipUnless(HAS_MATCHEDFILTER, "matchedfilter is not installed")
    def test_reconstruct_fine_template_block_length_cache(self):
        """Verify _fine_templates cache keys distinguish changing leaf block lengths."""
        import matchedfilter.time_domain as mf_td

        sample_rate = 2048.0
        seg_len = 64.0
        with tempfile.TemporaryDirectory() as tmpdir:
            bank_path = os.path.join(tmpdir, "bank_cache.hdf")
            _make_synthetic_fir_bank(
                bank_path, num_levels=2, sample_rate=sample_rate, seg_len=seg_len
            )
            n_samples = round(sample_rate * seg_len)
            bank = RatioFilterBank(
                bank_path,
                filter_length=n_samples // 2 + 1,
                delta_f=1.0 / seg_len,
                dtype=np.complex64,
                low_frequency_cutoff=30.0,
            )
            coarse_index = int(bank.top_indices[0])
            bank.build_children(coarse_index)
            top_template = bank.get_coarse_template(coarse_index)
            taps, counts, _ = bank.get_firs(coarse_index, level=1)

            leaf_1024 = mf_td.TimeDomainFilterBank(
                taps, counts, data_sample_rate=sample_rate, fft_lengths=[1024]
            )
            leaf_2048 = mf_td.TimeDomainFilterBank(
                taps, counts, data_sample_rate=sample_rate, fft_lengths=[2048]
            )

            tmpl_1024 = bank.reconstruct_fine_template(
                top_template, coarse_index, 0, leaf_1024
            )
            tmpl_2048 = bank.reconstruct_fine_template(
                top_template, coarse_index, 0, leaf_2048
            )

            self.assertEqual(len(tmpl_1024), 1024 // 2 + 1)
            self.assertEqual(len(tmpl_2048), 2048 // 2 + 1)
            self.assertAlmostEqual(float(tmpl_1024.delta_f), sample_rate / 1024.0)
            self.assertAlmostEqual(float(tmpl_2048.delta_f), sample_rate / 2048.0)
            self.assertIn((coarse_index, 0, 1024), bank._fine_templates)
            self.assertIn((coarse_index, 0, 2048), bank._fine_templates)
            bank.close_filehandler()

    @unittest.skipUnless(HAS_MATCHEDFILTER, "matchedfilter is not installed")
    def test_lazy_leaf_loading_and_memory_budget(self):
        """Lazy leaf tap loading and memory_budget preserve outputs without mutating segments."""
        sample_rate = 2048.0
        seg_len = 64.0
        n_samples = round(sample_rate * seg_len)
        t_inj = 32.0

        with tempfile.TemporaryDirectory() as tmpdir:
            bank_path = os.path.join(tmpdir, "bank_budget.hdf")
            htilde, delta_f, flen, f_low = _make_synthetic_fir_bank(
                bank_path, num_levels=2, sample_rate=sample_rate, seg_len=seg_len
            )
            bank = RatioFilterBank(
                bank_path,
                filter_length=flen,
                delta_f=delta_f,
                dtype=np.complex64,
                low_frequency_cutoff=f_low,
            )

            # get_firs(..., read_taps=False) returns metadata without reading taps,
            # and build_children equips Leaf nodes with lazy tap loaders
            coarse_index = int(bank.top_indices[0])
            taps_full, counts_full, fine_full, shifts_full = bank.get_firs(
                coarse_index, level=1, return_shifts=True, read_taps=True
            )
            taps_skip, counts_skip, fine_skip, shifts_skip = bank.get_firs(
                coarse_index, level=1, return_shifts=True, read_taps=False
            )
            self.assertIsNone(taps_skip)
            np.testing.assert_array_equal(counts_skip, counts_full)
            np.testing.assert_array_equal(fine_skip, fine_full)
            np.testing.assert_array_equal(shifts_skip, shifts_full)
            children, _ = bank.build_children(coarse_index)
            leaf = children[0].children[0]
            self.assertTrue(callable(leaf.taps))
            np.testing.assert_array_equal(leaf.taps(), taps_full)

            psd = (
                pycbc.psd.aLIGOZeroDetHighPower(flen, delta_f, f_low)
                * (pycbc.DYN_RANGE_FAC**2)
            ).astype(np.float32)
            sig_unit = htilde / float(
                sigma(htilde, psd=psd, low_frequency_cutoff=f_low)
            )
            freqs = np.arange(flen) * delta_f
            phase = np.exp(-2j * np.pi * freqs * t_inj).astype(np.complex64)
            rng = np.random.default_rng(19)
            segments = {}
            orig_segments = {}
            for ifo in ("H1", "L1"):
                noise_fd = TimeSeries(
                    rng.standard_normal(n_samples).astype(np.float32),
                    delta_t=1.0 / sample_rate,
                ).to_frequencyseries()
                w_fd = noise_fd.numpy() / np.sqrt(n_samples * sample_rate / 2.0)
                stilde = FrequencySeries(
                    (
                        w_fd * np.sqrt(np.maximum(psd.numpy(), 0.0))
                        + 14.0 * sig_unit.numpy() * phase
                    ).astype(np.complex64),
                    delta_f=delta_f,
                    epoch=1000.0,
                )
                stilde[0] = 0.0
                stilde[len(stilde) - 1] = 0.0
                stilde.psd = psd
                stilde.analyze = slice(4096, n_samples - 4096)
                stilde.cumulative_index = 4096
                segments[ifo] = [stilde]
                orig_segments[ifo] = stilde.numpy().copy()

            veto_chain = SignalConsistencyChain(
                SingleDetPowerChisq(num_bins=16),
                steps=["power"],
                window=int(sample_rate),
            )
            unbudgeted = MatchedFilterRatioControl(
                bank,
                segments,
                snr_threshold=6.0,
                high_frequency_cutoff=sample_rate * 0.45,
                cluster_window=1.0,
                memory_budget=None,
            )
            want, want_fup = unbudgeted.run(veto_callback=veto_chain.values)

            budgeted = MatchedFilterRatioControl(
                bank,
                segments,
                snr_threshold=6.0,
                high_frequency_cutoff=sample_rate * 0.45,
                cluster_window=1.0,
                memory_budget=1,
            )
            got, got_fup = budgeted.run(veto_callback=veto_chain.values)

            self.assertEqual(got_fup, want_fup)
            for ifo in ("H1", "L1"):
                np.testing.assert_array_equal(segments[ifo][0].numpy(), orig_segments[ifo])
                self.assertIsNone(getattr(segments[ifo][0], "overwhitened", None))
                self.assertEqual(sorted(got[ifo]), sorted(want[ifo]))
                for col in want[ifo]:
                    np.testing.assert_array_equal(got[ifo][col], want[ifo][col])
            self.assertEqual(bank._fine_templates, {})
            self.assertEqual(bank._parent_specs, {})
            bank.close_filehandler()

    @unittest.skipUnless(HAS_MATCHEDFILTER, "matchedfilter is not installed")
    def test_template_bank_parameters_subset_and_search(self):
        """Loading a parameter subset preserves dtypes/values and works in filtering."""
        sample_rate = 2048.0
        seg_len = 64.0
        n_samples = round(sample_rate * seg_len)
        t_inj = 32.0
        subset = ["template_hash", "f_lower", "mass1", "mass2"]

        with tempfile.TemporaryDirectory() as tmpdir:
            bank_path = os.path.join(tmpdir, "bank_subset.hdf")
            htilde, delta_f, flen, f_low = _make_synthetic_fir_bank(
                bank_path, num_levels=2, sample_rate=sample_rate, seg_len=seg_len
            )
            full_tbank = TemplateBank(bank_path)
            sub_tbank = TemplateBank(bank_path, parameters=subset)
            self.assertEqual(set(sub_tbank.parameters), set(subset))
            for key in subset:
                self.assertEqual(sub_tbank.table[key].dtype, full_tbank.table[key].dtype)
                np.testing.assert_array_equal(sub_tbank.table[key], full_tbank.table[key])
            full_tbank.file.close()
            sub_tbank.file.close()

            full_bank = RatioFilterBank(
                bank_path,
                filter_length=flen,
                delta_f=delta_f,
                dtype=np.complex64,
                low_frequency_cutoff=f_low,
            )
            sub_bank = RatioFilterBank(
                bank_path,
                filter_length=flen,
                delta_f=delta_f,
                dtype=np.complex64,
                low_frequency_cutoff=f_low,
                parameters=subset,
            )
            self.assertEqual(
                set(sub_bank.parameters), set(subset) | {"template_duration"}
            )

            psd = (
                pycbc.psd.aLIGOZeroDetHighPower(flen, delta_f, f_low)
                * (pycbc.DYN_RANGE_FAC**2)
            ).astype(np.float32)
            sig_unit = htilde / float(
                sigma(htilde, psd=psd, low_frequency_cutoff=f_low)
            )
            freqs = np.arange(flen) * delta_f
            phase = np.exp(-2j * np.pi * freqs * t_inj).astype(np.complex64)
            rng = np.random.default_rng(11)
            noise_fd = TimeSeries(
                rng.standard_normal(n_samples).astype(np.float32),
                delta_t=1.0 / sample_rate,
            ).to_frequencyseries()
            w_fd = noise_fd.numpy() / np.sqrt(n_samples * sample_rate / 2.0)
            stilde = FrequencySeries(
                (
                    w_fd * np.sqrt(np.maximum(psd.numpy(), 0.0))
                    + 15.0 * sig_unit.numpy() * phase
                ).astype(np.complex64),
                delta_f=delta_f,
                epoch=1000.0,
            )
            stilde[0] = 0.0
            stilde[len(stilde) - 1] = 0.0
            stilde.psd = psd
            stilde.analyze = slice(4096, n_samples - 4096)
            stilde.cumulative_index = 4096
            segments = {"H1": [stilde]}

            chain_full = SignalConsistencyChain(
                SingleDetPowerChisq(num_bins="13 + params.mass1 + params.mass2"),
                SingleDetSGChisq(full_bank, "16", None, ["mtotal>1:20-15,20-30"]),
                steps=["power", "sg"],
                window=int(sample_rate),
            )
            chain_sub = SignalConsistencyChain(
                SingleDetPowerChisq(num_bins="13 + params.mass1 + params.mass2"),
                SingleDetSGChisq(sub_bank, "16", None, ["mtotal>1:20-15,20-30"]),
                steps=["power", "sg"],
                window=int(sample_rate),
            )

            want, want_fup = MatchedFilterRatioControl(
                full_bank,
                segments,
                snr_threshold=6.0,
                high_frequency_cutoff=sample_rate * 0.45,
                cluster_window=1.0,
            ).run(veto_callback=chain_full.values)
            got, got_fup = MatchedFilterRatioControl(
                sub_bank,
                segments,
                snr_threshold=6.0,
                high_frequency_cutoff=sample_rate * 0.45,
                cluster_window=1.0,
            ).run(veto_callback=chain_sub.values)

            self.assertEqual(got_fup, want_fup)
            self.assertEqual(sorted(got["H1"]), sorted(want["H1"]))
            for col in want["H1"]:
                np.testing.assert_array_equal(got["H1"][col], want["H1"][col])
            full_bank.close_filehandler()
            sub_bank.close_filehandler()

    @unittest.skipUnless(HAS_MATCHEDFILTER, "matchedfilter is not installed")
    def test_on_top_streaming_matches_batched(self):
        """run(..., on_top=...) streams per-top triggers with exact parity."""
        sample_rate = 2048.0
        seg_len = 64.0
        n_samples = round(sample_rate * seg_len)
        t_inj = 32.0

        with tempfile.TemporaryDirectory() as tmpdir:
            bank_path = os.path.join(tmpdir, "bank_stream.hdf")
            htilde, delta_f, flen, f_low = _make_synthetic_fir_bank(
                bank_path, num_levels=2, sample_rate=sample_rate, seg_len=seg_len
            )
            bank = RatioFilterBank(
                bank_path,
                filter_length=flen,
                delta_f=delta_f,
                dtype=np.complex64,
                low_frequency_cutoff=f_low,
            )
            psd = (
                pycbc.psd.aLIGOZeroDetHighPower(flen, delta_f, f_low)
                * (pycbc.DYN_RANGE_FAC**2)
            ).astype(np.float32)
            sig_unit = htilde / float(
                sigma(htilde, psd=psd, low_frequency_cutoff=f_low)
            )
            freqs = np.arange(flen) * delta_f
            phase = np.exp(-2j * np.pi * freqs * t_inj).astype(np.complex64)
            rng = np.random.default_rng(23)
            segments = {}
            for ifo, snr_inj in (("H1", 15.0), ("L1", 4.5)):
                noise_fd = TimeSeries(
                    rng.standard_normal(n_samples).astype(np.float32),
                    delta_t=1.0 / sample_rate,
                ).to_frequencyseries()
                w_fd = noise_fd.numpy() / np.sqrt(n_samples * sample_rate / 2.0)
                stilde = FrequencySeries(
                    (
                        w_fd * np.sqrt(np.maximum(psd.numpy(), 0.0))
                        + snr_inj * sig_unit.numpy() * phase
                    ).astype(np.complex64),
                    delta_f=delta_f,
                    epoch=1000.0,
                )
                stilde[0] = 0.0
                stilde[len(stilde) - 1] = 0.0
                stilde.psd = psd
                stilde.analyze = slice(4096, n_samples - 4096)
                stilde.cumulative_index = 4096
                segments[ifo] = [stilde]

            veto_chain = SignalConsistencyChain(
                SingleDetPowerChisq(num_bins=16),
                steps=["power"],
                window=int(sample_rate),
            )
            control = MatchedFilterRatioControl(
                bank,
                segments,
                snr_threshold=6.0,
                high_frequency_cutoff=sample_rate * 0.45,
                cluster_window=1.0,
                followup_bin_width=0.1,
                followup_num_bins=20,
                followup_keep_loudest=5,
            )
            want, want_fup = control.run(veto_callback=veto_chain.values)

            streamed_calls = []

            def collect_top(worker_trigs, worker_followup):
                streamed_calls.append((worker_trigs, worker_followup))

            got_ret, got_fup = control.run(
                veto_callback=veto_chain.values, on_top=collect_top
            )

            self.assertEqual(len(streamed_calls), len(bank.top_indices))
            self.assertEqual(got_fup, want_fup)
            for ifo in ("H1", "L1"):
                self.assertEqual(got_ret[ifo], {})
                col_lists = {}
                for worker_trigs, _ in streamed_calls:
                    for col, arr in worker_trigs[ifo].items():
                        if len(arr) > 0:
                            col_lists.setdefault(col, []).append(arr)
                streamed_ifo = {
                    col: np.concatenate(arrs) for col, arrs in col_lists.items()
                }
                self.assertEqual(sorted(streamed_ifo), sorted(want[ifo]))
                for col in want[ifo]:
                    np.testing.assert_array_equal(streamed_ifo[col], want[ifo][col])

            # Verify on_top streaming with cores > 1 matches batched output
            par_calls = []

            def collect_parallel(worker_trigs, worker_followup):
                par_calls.append((worker_trigs, worker_followup))

            par_ret, par_fup = MatchedFilterRatioControl(
                bank,
                segments,
                snr_threshold=6.0,
                high_frequency_cutoff=sample_rate * 0.45,
                cluster_window=1.0,
                followup_bin_width=0.1,
                followup_num_bins=20,
                followup_keep_loudest=5,
                cores=2,
            ).run(veto_callback=veto_chain.values, on_top=collect_parallel)

            self.assertEqual(len(par_calls), len(bank.top_indices))
            self.assertEqual(par_fup, want_fup)
            for ifo in ("H1", "L1"):
                self.assertEqual(par_ret[ifo], {})
                col_lists = {}
                for worker_trigs, _ in par_calls:
                    for col, arr in worker_trigs[ifo].items():
                        if len(arr) > 0:
                            col_lists.setdefault(col, []).append(arr)
                par_ifo = {
                    col: np.concatenate(arrs) for col, arrs in col_lists.items()
                }
                self.assertEqual(sorted(par_ifo), sorted(want[ifo]))
                for col in want[ifo]:
                    np.testing.assert_array_equal(par_ifo[col], want[ifo][col])
            bank.close_filehandler()


if __name__ == "__main__":
    unittest.main()
