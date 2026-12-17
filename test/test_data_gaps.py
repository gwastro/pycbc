# Copyright (C) 2026  The PyCBC team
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
"""
Tests for reading and analyzing data with gaps: frame reading with missing
files, filling gaps with zeros, and the gap handling of the inference data
utilities. All data are synthetic, and no network is used.
"""

import copy
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy
from igwn_segments import segment, segmentlist
from utils import simple_exit

from pycbc.frame import read_frame, write_frame
from pycbc.inference.models import data_utils
from pycbc.inference.models.data_utils import (
    NoValidDataError,
    data_from_cli,
    data_opts_from_config,
    least_valid_shift,
)
from pycbc.strain import fill_gaps, from_cli_single_ifo, nonfinite_segments
from pycbc.types import TimeSeries
from pycbc.workflow import WorkflowConfigParser

# A neutral GPS time
TRIGGER = 1000000000
RATE = 1024


def noise(start, duration, seed):
    """White noise at RATE from GPS time `start`."""
    rng = numpy.random.default_rng(seed)
    return TimeSeries(
        rng.normal(size=int(duration * RATE)), delta_t=1.0 / RATE, epoch=start
    )


def write_files(directory, ifo, series, spans, nan_spans=()):
    """
    Write the parts of `series` in `spans` (GPS start, end) as GWOSC HDF5
    files, with the samples in `nan_spans` set to NaN. Return the paths.
    """
    data = series.copy()
    for start, end in nan_spans:
        i = int((start - float(data.start_time)) * RATE)
        j = int((end - float(data.start_time)) * RATE)
        data.numpy()[i:j] = numpy.nan
    paths = []
    for start, end in spans:
        path = str(Path(directory) / f"{ifo[0]}-{ifo}_TEST-{start}-{end - start}.hdf")
        write_frame(path, f"{ifo}:STRAIN", data.time_slice(start, end))
        paths.append(path)
    return paths


class TestReadMissing(unittest.TestCase):
    """Reading frame files that do not cover the whole span."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.series = noise(TRIGGER - 64, 128, 0)
        # files cover [-64, -16) and [0, 64); [-16, 0) has no file
        self.files = write_files(
            self.tmp.name,
            "H1",
            self.series,
            [(TRIGGER - 64, TRIGGER - 16), (TRIGGER, TRIGGER + 64)],
        )

    def tearDown(self):
        self.tmp.cleanup()

    def test_missing_raises_by_default(self):
        with self.assertRaises(ValueError):
            read_frame(self.files, "H1:STRAIN", TRIGGER - 32, TRIGGER + 32)

    def test_missing_filled(self):
        data = read_frame(
            self.files,
            "H1:STRAIN",
            TRIGGER - 72,
            TRIGGER + 72,
            missing_value=numpy.nan,
        )
        self.assertEqual(float(data.start_time), TRIGGER - 72)
        self.assertEqual(len(data), 144 * RATE)
        self.assertEqual(
            nonfinite_segments(data),
            [
                (TRIGGER - 72, TRIGGER - 64),
                (TRIGGER - 16, TRIGGER),
                (TRIGGER + 64, TRIGGER + 72),
            ],
        )
        # the data that are covered are read unchanged
        whole = read_frame(self.files[1], "H1:STRAIN", TRIGGER, TRIGGER + 64)
        numpy.testing.assert_array_equal(
            data.time_slice(TRIGGER, TRIGGER + 64).numpy(), whole.numpy()
        )
        numpy.testing.assert_array_equal(
            data.time_slice(TRIGGER - 64, TRIGGER - 16).numpy(),
            self.series.time_slice(TRIGGER - 64, TRIGGER - 16).numpy(),
        )

    def test_same_as_contiguous_read(self):
        """With full coverage, filling changes nothing."""
        plain = read_frame(self.files[1], "H1:STRAIN", TRIGGER + 3, TRIGGER + 40)
        filled = read_frame(
            self.files, "H1:STRAIN", TRIGGER + 3, TRIGGER + 40, missing_value=numpy.nan
        )
        self.assertEqual(plain.start_time, filled.start_time)
        numpy.testing.assert_array_equal(plain.numpy(), filled.numpy())

    def test_nothing_covered(self):
        data = read_frame(
            self.files,
            "H1:STRAIN",
            TRIGGER - 12,
            TRIGGER - 4,
            missing_value=numpy.nan,
        )
        self.assertEqual(len(data), 8 * RATE)
        self.assertEqual(data.delta_t, 1.0 / RATE)
        self.assertTrue(numpy.isnan(data.numpy()).all())


class TestFillGaps(unittest.TestCase):
    """Filling NaN in a time series with tapered zeros."""

    def setUp(self):
        self.series = noise(TRIGGER - 32, 64, 1)
        self.gapped = self.series.copy()
        self.i, self.j = 20 * RATE, 22 * RATE
        self.gapped.numpy()[self.i : self.j] = numpy.nan

    def test_fill(self):
        data = self.gapped.copy()
        filled = fill_gaps(data, 1.0)
        self.assertEqual(filled, [(TRIGGER - 12, TRIGGER - 10)])
        self.assertTrue(numpy.isfinite(data.numpy()).all())
        numpy.testing.assert_array_equal(data.numpy()[self.i : self.j], 0)
        # half-Hann taper over 1 s on each side, as gate_data's window
        taper = 0.5 * (1 + numpy.cos(numpy.pi * numpy.arange(RATE) / RATE))
        orig = self.series.numpy()
        numpy.testing.assert_allclose(
            data.numpy()[self.i - RATE : self.i], orig[self.i - RATE : self.i] * taper
        )
        numpy.testing.assert_allclose(
            data.numpy()[self.j : self.j + RATE],
            orig[self.j : self.j + RATE] * taper[::-1],
        )
        # the rest is unchanged
        numpy.testing.assert_array_equal(
            data.numpy()[: self.i - RATE], orig[: self.i - RATE]
        )
        numpy.testing.assert_array_equal(
            data.numpy()[self.j + RATE :], orig[self.j + RATE :]
        )

    def test_no_gap(self):
        data = self.series.copy()
        self.assertEqual(fill_gaps(data, 1.0), [])
        numpy.testing.assert_array_equal(data.numpy(), self.series.numpy())

    def test_gap_at_edges(self):
        data = self.series.copy()
        data.numpy()[: RATE // 2] = numpy.nan
        data.numpy()[-3:] = numpy.nan
        filled = fill_gaps(data, 1.0)
        self.assertEqual(len(filled), 2)
        self.assertTrue(numpy.isfinite(data.numpy()).all())
        self.assertEqual(data.numpy()[RATE // 2 + RATE], self.series[RATE // 2 + RATE])


class TestFromCli(unittest.TestCase):
    """The fill happens before the data are conditioned."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        series = noise(TRIGGER - 64, 128, 2)
        gap = [(TRIGGER - 10, TRIGGER - 8)]
        self.nan_files = write_files(
            Path(self.tmp.name), "H1", series, [(TRIGGER - 64, TRIGGER + 64)], gap
        )
        # the same data, filled before they are written
        prefilled = series.copy()
        prefilled.numpy()[54 * RATE : 56 * RATE] = numpy.nan
        fill_gaps(prefilled, 1.0)
        (Path(self.tmp.name) / "pre").mkdir()
        self.pre_files = write_files(
            Path(self.tmp.name) / "pre", "H1", prefilled, [(TRIGGER - 64, TRIGGER + 64)]
        )
        parser = data_utils.create_data_parser()
        self.opts = parser.parse_args(
            [
                "--instruments",
                "H1",
                "--analysis-start-time",
                "0",
                "--analysis-end-time",
                "0",
                "--channel-name",
                "H1:STRAIN",
                "--frame-files",
                *[f"H1:{f}" for f in self.nan_files],
                "--strain-high-pass",
                "15",
                "--sample-rate",
                "256",
                "--pad-data",
                "8",
            ]
        )
        self.opts.gps_start_time = TRIGGER - 40
        self.opts.gps_end_time = TRIGGER + 20

    def tearDown(self):
        self.tmp.cleanup()

    def test_same_as_prefilled_frames(self):
        filled = from_cli_single_ifo(self.opts, "H1", precision="double", gap_taper=1.0)
        self.assertEqual(filled.filled_gaps, [(TRIGGER - 10, TRIGGER - 8)])
        opts = copy.deepcopy(self.opts)
        opts.frame_files = {"H1": self.pre_files}
        prefilled = from_cli_single_ifo(opts, "H1", precision="double")
        self.assertFalse(hasattr(prefilled, "filled_gaps"))
        numpy.testing.assert_array_equal(filled.numpy(), prefilled.numpy())
        self.assertTrue(numpy.isfinite(filled.numpy()).all())

    def test_unfilled_keeps_nan(self):
        data = from_cli_single_ifo(self.opts, "H1", precision="double")
        self.assertTrue(numpy.isnan(data.numpy()).any())


class TestLeastValidShift(unittest.TestCase):
    def setUp(self):
        self.valid = segmentlist([segment(0, 100), segment(110, 400)])

    def test_no_shift_needed(self):
        self.assertEqual(least_valid_shift(self.valid, 150, 250, 5, 100), 0)

    def test_least_shift(self):
        # [105, 205) widened by 5 s overlaps the gap [100, 110)
        self.assertEqual(least_valid_shift(self.valid, 105, 205, 5, 100), 10)
        self.assertEqual(least_valid_shift(self.valid, 102, 302, 0, 100), 8)
        self.assertEqual(least_valid_shift(self.valid, 50, 108, 0, 100), -8)
        # the margin counts: [45, 75) widened by 5 s clears [50, 60) at +20
        valid = segmentlist([segment(0, 50), segment(60, 400)])
        self.assertEqual(least_valid_shift(valid, 45, 75, 5, 100), 20)
        self.assertEqual(least_valid_shift(valid, 45, 75, 0, 100), 15)

    def test_fractional_gap_edge(self):
        """
        A gap ending 122.6 s before the window's center, a 288 s window and a
        9 s margin (pad-data 8 s + 1 s): the window moves to [-113, 175).
        """
        valid = segmentlist([segment(-1000, -200), segment(-122.6, 1000)])
        shift = least_valid_shift(valid, -144, 144, 9, 304, contain=(-30, 6))
        self.assertEqual(shift, 31)

    def test_left_first(self):
        """At equal distance the left shift wins, as in check_validtimes."""
        valid = segmentlist([segment(0, 100), segment(105, 400)])
        self.assertEqual(least_valid_shift(valid, 90, 115, 0, 100), -15)

    def test_containment(self):
        # [95, 195) must clear the gap and still contain [150, 190)
        self.assertEqual(
            least_valid_shift(self.valid, 95, 195, 0, 100, contain=(150, 190)), 15
        )
        self.assertIsNone(
            least_valid_shift(self.valid, 95, 195, 0, 100, contain=(98, 190))
        )

    def test_no_shift_allowed(self):
        self.assertIsNone(least_valid_shift(self.valid, 95, 195, 0, 0))


class TestDataFromCli(unittest.TestCase):
    """
    Three detectors around a neutral GPS time:

    * H1 has NaN from -60 to -50 s, in its PSD window only;
    * L1 has no file from -10 to -8 s, inside its analysis segment;
    * V1 has data only until -30 s, before its analysis segment.
    """

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        start = TRIGGER - 400
        files = {
            "H1": write_files(
                self.tmp.name,
                "H1",
                noise(start, 800, 3),
                [(start, TRIGGER + 400)],
                [(TRIGGER - 60, TRIGGER - 50)],
            ),
            "L1": write_files(
                self.tmp.name,
                "L1",
                noise(start, 800, 4),
                [(start, TRIGGER - 10), (TRIGGER - 8, TRIGGER + 400)],
            ),
            "V1": write_files(
                self.tmp.name, "V1", noise(start, 800, 5), [(start, TRIGGER - 30)]
            ),
        }
        self.data = {
            "instruments": "H1 L1 V1",
            "trigger-time": str(TRIGGER),
            "analysis-start-time": "-16",
            "analysis-end-time": "4",
            "psd-estimation": "median-mean",
            "psd-start-time": "-64",
            "psd-end-time": "64",
            "psd-segment-length": "4",
            "psd-segment-stride": "2",
            "psd-inverse-length": "4",
            "pad-data": "4",
            "strain-high-pass": "15",
            "sample-rate": "256",
            "channel-name": "H1:STRAIN L1:STRAIN V1:STRAIN",
            "frame-files": " ".join(
                f"{ifo}:{f}" for ifo, paths in files.items() for f in paths
            ),
            "dq-source": "frames",
        }

    def tearDown(self):
        self.tmp.cleanup()

    def opts(self, **changes):
        """Data options from a [data] section with the given changes."""
        data = dict(self.data, **changes)
        data = {key: value for key, value in data.items() if value is not None}
        path = Path(self.tmp.name) / "data.ini"
        with path.open("w") as f:
            f.write("[data]\n")
            for key, value in data.items():
                f.write(f"{key} = {value}\n")
        cp = WorkflowConfigParser([str(path)])
        return data_opts_from_config(
            cp, "data", dict.fromkeys(["H1", "L1", "V1"], 20.0)
        )

    def test_gaps(self):
        strain, psd_strain = data_from_cli(
            self.opts(),
            check_for_valid_times=True,
            shift_psd_times_to_valid=True,
            allow_data_gaps=True,
        )
        # V1 has no data in its analysis segment
        self.assertEqual(sorted(strain), ["H1", "L1"])
        self.assertEqual(sorted(psd_strain), ["H1", "L1"])
        # the analysis segment is [-18, 6), padded by psd-inverse-length / 2
        for data in strain.values():
            self.assertEqual(float(data.start_time), TRIGGER - 18)
            self.assertEqual(float(data.end_time), TRIGGER + 6)
            self.assertTrue(numpy.isfinite(data.numpy()).all())
        self.assertEqual(strain["H1"].filled_gaps, [])
        self.assertEqual(strain["L1"].filled_gaps, [(TRIGGER - 10, TRIGGER - 8)])
        # H1: the PSD data [-68, 68) are 5 s from the gap after +19 s, and
        # still contain the analysis segment
        self.assertEqual(float(psd_strain["H1"].start_time), TRIGGER - 64 + 19)
        self.assertEqual(float(psd_strain["H1"].end_time), TRIGGER + 64 + 19)
        # L1: the PSD data need not contain the analysis segment, which has
        # the gap; +61 s puts them 5 s after it
        self.assertEqual(float(psd_strain["L1"].start_time), TRIGGER - 64 + 61)

    def test_containment(self):
        """
        A gap 4.5 s after the analysis data: a window shifted left to clear
        it by 5 s no longer contains the analysis segment, so the detector
        is not used. With a 0.4 s clearance a -58 s shift still contains it.
        """
        directory = Path(self.tmp.name) / "containment"
        directory.mkdir()
        files = write_files(
            directory,
            "H1",
            noise(TRIGGER - 400, 800, 7),
            [(TRIGGER - 400, TRIGGER + 400)],
            [(TRIGGER + 10.5, TRIGGER + 11.5)],
        )
        changes = {"instruments": "H1", "frame-files": f"H1:{files[0]}"}
        _, psd_strain = data_from_cli(
            self.opts(**changes, **{"psd-gap-clearance": "0.4"}),
            check_for_valid_times=True,
            shift_psd_times_to_valid=True,
            allow_data_gaps=True,
        )
        self.assertEqual(float(psd_strain["H1"].start_time), TRIGGER - 64 - 58)
        with self.assertRaises(NoValidDataError):
            data_from_cli(
                self.opts(**changes),
                check_for_valid_times=True,
                shift_psd_times_to_valid=True,
                allow_data_gaps=True,
            )

    def test_clearance_per_detector(self):
        _, psd_strain = data_from_cli(
            self.opts(**{"psd-gap-clearance": "H1:3 L1:1 V1:1"}),
            check_for_valid_times=True,
            shift_psd_times_to_valid=True,
            allow_data_gaps=True,
        )
        self.assertEqual(float(psd_strain["H1"].start_time), TRIGGER - 64 + 21)
        self.assertEqual(float(psd_strain["L1"].start_time), TRIGGER - 64 + 61)

    def test_no_shift(self):
        """Without shifting, H1 and L1 have gaps in their PSD data."""
        with self.assertRaises(NoValidDataError):
            data_from_cli(
                self.opts(),
                check_for_valid_times=True,
                allow_data_gaps=True,
            )
        strain, _ = data_from_cli(
            self.opts(**{"psd-start-time": "100", "psd-end-time": "228"}),
            check_for_valid_times=True,
            allow_data_gaps=True,
        )
        self.assertEqual(sorted(strain), ["H1", "L1"])

    def test_err_on_missing(self):
        with self.assertRaises(NoValidDataError):
            data_from_cli(
                self.opts(),
                check_for_valid_times=True,
                shift_psd_times_to_valid=True,
                err_on_missing_detectors=True,
                allow_data_gaps=True,
            )
        strain, _ = data_from_cli(
            self.opts(instruments="H1 L1"),
            check_for_valid_times=True,
            shift_psd_times_to_valid=True,
            err_on_missing_detectors=True,
            allow_data_gaps=True,
        )
        self.assertEqual(sorted(strain), ["H1", "L1"])

    def test_no_psd_times(self):
        """A gap in the data the PSD would be estimated from drops L1."""
        strain, psd_strain = data_from_cli(
            self.opts(**{"psd-start-time": None, "psd-end-time": None}),
            check_for_valid_times=True,
            allow_data_gaps=True,
        )
        self.assertEqual(sorted(strain), ["H1"])
        self.assertIsNone(psd_strain)

    def test_needs_frames_source(self):
        for opts, check in [
            (self.opts(**{"dq-source": "GWOSC"}), True),
            (self.opts(), False),
        ]:
            with self.assertRaises(ValueError):
                data_from_cli(opts, check_for_valid_times=check, allow_data_gaps=True)

    def test_frames_source_without_gaps(self):
        """Without allow-data-gaps, a gap still drops the detector."""
        strain, psd_strain = data_from_cli(
            self.opts(),
            check_for_valid_times=True,
            shift_psd_times_to_valid=True,
        )
        self.assertEqual(sorted(strain), ["H1"])
        # the existing shift needs only the padded PSD data to be valid
        self.assertEqual(float(psd_strain["H1"].start_time), TRIGGER - 64 + 18)

    def test_default_unchanged(self):
        """
        The DQ query path is the same as before, and gives what the frames
        source gives when the segments match the data.
        """
        valid = {
            "H1": segmentlist(
                [
                    segment(TRIGGER - 400, TRIGGER - 60),
                    segment(TRIGGER - 50, TRIGGER + 400),
                ]
            ),
            "L1": segmentlist(
                [
                    segment(TRIGGER - 400, TRIGGER - 10),
                    segment(TRIGGER - 8, TRIGGER + 400),
                ]
            ),
            "V1": segmentlist([segment(TRIGGER - 400, TRIGGER - 30)]),
        }

        def query_flag(ifo, name, start, end, **kwargs):
            self.assertEqual(name, "DATA")
            self.assertEqual(kwargs["source"], "GWOSC")
            return valid[ifo] & segmentlist([segment(start, end)])

        with mock.patch("pycbc.dq.query_flag", side_effect=query_flag):
            strain, psd_strain = data_from_cli(
                self.opts(**{"dq-source": "GWOSC"}),
                check_for_valid_times=True,
                shift_psd_times_to_valid=True,
            )
        self.assertEqual(sorted(strain), ["H1"])
        self.assertEqual(float(psd_strain["H1"].start_time), TRIGGER - 64 + 18)


class TestModelMetadata(unittest.TestCase):
    """A model loaded with allow-data-gaps writes the filled gaps."""

    def test_filled_gaps_written(self):
        from pycbc.inference.io import PosteriorFile
        from pycbc.inference.models import GaussianNoise

        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        start = TRIGGER - 400
        files = write_files(
            tmp.name,
            "H1",
            noise(start, 800, 6),
            [(start, TRIGGER + 400)],
            [(TRIGGER - 10, TRIGGER - 8)],
        )
        ini = f"""
[model]
name = gaussian_noise
low-frequency-cutoff = 20
check-for-valid-times =
shift-psd-times-to-valid =
allow-data-gaps =

[variable_params]
tc =

[static_params]
approximant = TaylorF2
f_lower = 20
mass1 = 1.4
mass2 = 1.4
distance = 100
ra = 0
dec = 0
polarization = 0
inclination = 0

[prior-tc]
name = uniform
min-tc = {TRIGGER - 0.1}
max-tc = {TRIGGER + 0.1}

[data]
instruments = H1
trigger-time = {TRIGGER}
analysis-start-time = -16
analysis-end-time = 4
psd-estimation = median-mean
psd-start-time = -64
psd-end-time = 64
psd-segment-length = 4
psd-segment-stride = 2
psd-inverse-length = 4
pad-data = 4
strain-high-pass = 15
sample-rate = 256
channel-name = H1:STRAIN
frame-files = H1:{files[0]}
dq-source = frames
"""
        path = Path(tmp.name) / "model.ini"
        path.write_text(ini)
        model = GaussianNoise.from_config(WorkflowConfigParser([str(path)]))
        self.assertEqual(model.filled_gaps, {"H1": [(TRIGGER - 10, TRIGGER - 8)]})
        self.assertEqual(
            model.psd_segments["H1"], (TRIGGER - 64 + 61, TRIGGER + 64 + 61)
        )
        out = Path(tmp.name) / "out.hdf"
        with PosteriorFile(str(out), "w") as fp:
            model.write_metadata(fp)
        with PosteriorFile(str(out), "r") as fp:
            numpy.testing.assert_array_equal(
                fp.attrs["H1_filled_gaps"], [[TRIGGER - 10, TRIGGER - 8]]
            )


suite = unittest.TestSuite()
for case in [
    TestReadMissing,
    TestFillGaps,
    TestFromCli,
    TestLeastValidShift,
    TestDataFromCli,
    TestModelMetadata,
]:
    suite.addTest(unittest.TestLoader().loadTestsFromTestCase(case))

if __name__ == "__main__":
    results = unittest.TextTestRunner(verbosity=2).run(suite)
    simple_exit(results)
