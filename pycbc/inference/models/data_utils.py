# Copyright (C) 2018  Collin Capano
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

"""Utilities for loading data for models."""

import copy
import logging
from argparse import ArgumentParser
from time import sleep

import numpy
from igwn_segments import segment, segmentlist

try:
    from mpi4py import MPI
except ImportError:
    MPI = None

from pycbc import dq, strain
from pycbc.psd import (
    from_cli_multi_ifos as psd_from_cli_multi_ifos,
)
from pycbc.psd import (
    insert_psd_option_group_multi_ifo,
    verify_psd_options_multi_ifo,
)
from pycbc.strain import (
    apply_gates_to_fd,
    apply_gates_to_td,
    gates_from_cli,
    psd_gates_from_cli,
    verify_strain_options_multi_ifo,
)
from pycbc.types import MultiDetOptionAction, copy_opts_for_single_ifo

logger = logging.getLogger(__name__)


def strain_from_cli_multi_ifos(*args, **kwargs):
    """
    Wrapper around strain.from_cli_multi_ifos that tries a few times before
    quiting.

    When running in a parallel environment, multiple concurrent queries to the
    segment data base can cause time out errors. If that happens, this will
    sleep for a few seconds, then try again a few times before giving up.
    """
    count = 0
    while count < 3:
        try:
            return strain.from_cli_multi_ifos(*args, **kwargs)
        except RuntimeError as e:
            exception = e
            count += 1
            sleep(10)
    # if get to here, we've tries 3 times and still got an error, so exit
    raise exception


#
# =============================================================================
#
#                   Utilities for gravitational-wave data
#
# =============================================================================
#
class NoValidDataError(Exception):
    """
    This should be raised if a continous segment of valid data could not be
    found.
    """


def create_data_parser():
    """Creates an argument parser for loading GW data."""
    parser = ArgumentParser()
    # add data options
    parser.add_argument(
        "--instruments",
        type=str,
        nargs="+",
        required=True,
        help="Instruments to analyze, eg. H1 L1.",
    )
    parser.add_argument(
        "--trigger-time",
        type=float,
        default=0.0,
        help="Reference GPS time (at geocenter) from which "
        "the (anlaysis|psd)-(start|end)-time options are "
        "measured. The integer seconds will be used. "
        "Default is 0; i.e., if not provided, "
        "the analysis and psd times should be in GPS "
        "seconds.",
    )
    parser.add_argument(
        "--analysis-start-time",
        type=int,
        required=True,
        nargs="+",
        action=MultiDetOptionAction,
        metavar="IFO:TIME",
        help="The start time to use for the analysis, "
        "measured with respect to the trigger-time. "
        "If psd-inverse-length is provided, the given "
        "start time will be padded by half that length "
        "to account for wrap-around effects.",
    )
    parser.add_argument(
        "--analysis-end-time",
        type=int,
        required=True,
        nargs="+",
        action=MultiDetOptionAction,
        metavar="IFO:TIME",
        help="The end time to use for the analysis, "
        "measured with respect to the trigger-time. "
        "If psd-inverse-length is provided, the given "
        "end time will be padded by half that length "
        "to account for wrap-around effects.",
    )
    parser.add_argument(
        "--psd-start-time",
        type=int,
        default=None,
        nargs="+",
        action=MultiDetOptionAction,
        metavar="IFO:TIME",
        help="Start time to use for PSD estimation, measured "
        "with respect to the trigger-time.",
    )
    parser.add_argument(
        "--psd-end-time",
        type=int,
        default=None,
        nargs="+",
        action=MultiDetOptionAction,
        metavar="IFO:TIME",
        help="End time to use for PSD estimation, measured "
        "with respect to the trigger-time.",
    )
    parser.add_argument(
        "--data-conditioning-low-freq",
        type=float,
        nargs="+",
        action=MultiDetOptionAction,
        metavar="IFO:FLOW",
        dest="low_frequency_cutoff",
        help="Low frequency cutoff of the data. Needed for "
        "PSD estimation and when creating fake strain. "
        "If not provided, will use the model's "
        "low-frequency-cutoff.",
    )
    insert_psd_option_group_multi_ifo(parser)
    strain.insert_strain_option_group_multi_ifo(parser, gps_times=False)
    strain.add_gate_option_group(parser)
    # add arguments for dq
    dqgroup = parser.add_argument_group("Options for quering data quality (DQ)")
    dqgroup.add_argument(
        "--dq-segment-name",
        default="DATA",
        help='The status flag to query for data quality. Default is "DATA".',
    )
    dqgroup.add_argument(
        "--dq-source",
        choices=["any", "GWOSC", "dqsegdb", "frames"],
        default="any",
        help='Where to look for DQ information. If "any" '
        "(the default) will first try GWOSC, then "
        'dqsegdb. If "frames", the valid times are those at '
        "which the frame data are finite, and a stretch that "
        "no frame file covers is not valid; this needs no "
        "network, and --dq-segment-name is not used.",
    )
    dqgroup.add_argument(
        "--dq-server",
        default="https://segments.igwn.org",
        help="The server to use for dqsegdb.",
    )
    dqgroup.add_argument(
        "--veto-definer",
        default=None,
        help="Path to a veto definer file that defines "
        "groups of flags, which themselves define a set "
        "of DQ segments.",
    )
    dqgroup.add_argument(
        "--gap-taper-duration",
        type=float,
        nargs="+",
        action=MultiDetOptionAction,
        default=1.0,
        metavar="IFO:SECONDS",
        help="Only used if the model allows data gaps. A gap in the "
        "analysis data is filled with zeros, and the data on each "
        "side are tapered to zero over this many seconds. Default 1.",
    )
    dqgroup.add_argument(
        "--psd-gap-clearance",
        type=float,
        nargs="+",
        action=MultiDetOptionAction,
        default=1.0,
        metavar="IFO:SECONDS",
        help="Only used if the model allows data gaps. The PSD data, "
        "padded by --pad-data, must also be this many seconds from "
        "any gap. Default 1.",
    )
    return parser


def valid_segments_from_frames(opts, detector, gps_start, gps_end, chunk=256):
    """
    Finds the times at which a detector's frame data are finite.

    The raw strain is read from the frame files, frame cache or frame type
    given in the data options, ``chunk`` seconds at a time. Samples that are
    NaN or infinite, which is how GWOSC marks missing data, and stretches that
    no frame file covers are not valid.

    Parameters
    ----------
    opts : ArgumentParser parsed args
        The data options (the sort of thing returned by
        :py:func:`data_opts_from_config`).
    detector : str
        The name of the detector; e.g., 'H1'.
    gps_start : float
        The GPS start time of the span to check.
    gps_end : float
        The GPS end time of the span to check.
    chunk : float, optional
        Length in seconds of the data read at once. Default 256.

    Returns
    -------
    igwn_segments.segmentlist
        The valid times in the span.

    """
    single = copy_opts_for_single_ifo(opts, detector)
    if not (single.frame_type or single.frame_files or single.frame_cache):
        raise ValueError(
            f"The frames DQ source needs frame-files, frame-cache or "
            f"frame-type for {detector}"
        )
    valid = segmentlist([])
    for start in numpy.arange(gps_start, gps_end, chunk):
        end = min(start + chunk, gps_end)
        data = strain.read_frame_strain(single, start, end, missing_value=numpy.nan)
        span = segmentlist([segment(float(data.start_time), float(data.end_time))])
        gaps = segmentlist(segment(*gap) for gap in strain.nonfinite_segments(data))
        valid |= span - gaps
    return valid.coalesce()


def query_valid_segments(
    detector, gps_start, gps_end, segment_name="DATA", strain_opts=None, **kwargs
):
    r"""
    Gets the valid times of a detector from its DQ source.

    Parameters
    ----------
    detector : str
        The name of the detector; e.g., 'H1'.
    gps_start : float
        The GPS start time of the span to query.
    gps_end : float
        The GPS end time of the span to query.
    segment_name : str, optional
        The status flag to query; passed to :py:func:`pycbc.dq.query_flag`.
        Default is "DATA".
    strain_opts : ArgumentParser parsed args, optional
        The data options. Needed if ``source`` is ``'frames'``.
    \**kwargs :
        All other keyword arguments are passed to
        :py:func:`pycbc.dq.query_flag`. If ``source`` is ``'frames'``, the
        times are found by :py:func:`valid_segments_from_frames` instead, and
        the other keyword arguments are not used.

    Returns
    -------
    igwn_segments.segmentlist
        The valid times.

    """
    if kwargs.get("source") == "frames":
        if strain_opts is None:
            raise ValueError("The frames DQ source needs the data options")
        return valid_segments_from_frames(strain_opts, detector, gps_start, gps_end)
    # if we're running in an mpi enviornment and we're not the parent process,
    # we'll wait before quering the segment database. This will result in
    # getting the segments from the cache, so as not to overload the database
    if MPI is not None and (
        MPI.COMM_WORLD.Get_size() > 1 and MPI.COMM_WORLD.Get_rank() != 0
    ):
        # we'll wait for 2 minutes
        sleep(120)
    return dq.query_flag(
        detector, segment_name, gps_start, gps_end, cache=True, **kwargs
    )


def check_validtimes(
    detector,
    gps_start,
    gps_end,
    shift_to_valid=False,
    max_shift=None,
    segment_name="DATA",
    **kwargs,
):
    r"""
    Checks DQ server to see if the given times are in a valid segment.

    If the ``shift_to_valid`` flag is provided, the times will be shifted left
    or right to try to find a continous valid block nearby. The shifting starts
    by shifting the times left by 1 second. If that does not work, it shifts
    the times right by one second. This continues, increasing the shift time by
    1 second, until a valid block could be found, or until the shift size
    exceeds ``max_shift``.

    If the given times are not in a continuous valid segment, or a valid block
    cannot be found nearby, a ``NoValidDataError`` is raised.

    Parameters
    ----------
    detector : str
        The name of the detector to query; e.g., 'H1'.
    gps_start : int
        The GPS start time of the segment to query.
    gps_end : int
        The GPS end time of the segment to query.
    shift_to_valid : bool, optional
        If True, will try to shift the gps start and end times to the nearest
        continous valid segment of data. Default is False.
    max_shift : int, optional
        The maximum number of seconds to try to shift left or right to find
        a valid segment. Default is ``gps_end - gps_start``.
    segment_name : str, optional
        The status flag to query; passed to :py:func:`pycbc.dq.query_flag`.
        Default is "DATA".
    \**kwargs :
        All other keyword arguments are passed to
        :py:func:`query_valid_segments`.

    Returns
    -------
    use_start : int
        The start time to use. If ``shift_to_valid`` is True, this may differ
        from the given GPS start time.
    use_end : int
        The end time to use. If ``shift_to_valid`` is True, this may differ
        from the given GPS end time.

    """
    # expand the times checked encase we need to shift
    if max_shift is None:
        max_shift = int(gps_end - gps_start)
    check_start = gps_start - max_shift
    check_end = gps_end + max_shift
    validsegs = query_valid_segments(
        detector, check_start, check_end, segment_name=segment_name, **kwargs
    )
    use_start = gps_start
    use_end = gps_end
    # shift if necessary
    if shift_to_valid:
        shiftsize = 1
        while (use_start, use_end) not in validsegs and shiftsize < max_shift:
            # try shifting left
            use_start = gps_start - shiftsize
            use_end = gps_end - shiftsize
            if (use_start, use_end) not in validsegs:
                # try shifting right
                use_start = gps_start + shiftsize
                use_end = gps_end + shiftsize
            shiftsize += 1
    # check that we have a valid range
    if (use_start, use_end) not in validsegs:
        raise NoValidDataError(
            f"Could not find a continous valid segment in in detector {detector}"
        )
    return use_start, use_end


def detectors_with_valid_data(
    detectors,
    gps_start_times,
    gps_end_times,
    pad_data=None,
    err_on_missing_detectors=False,
    **kwargs,
):
    r"""
    Determines which detectors have valid data.

    Parameters
    ----------
    detectors : list of str
        Names of the detector names to check.
    gps_start_times : dict
        Dictionary of detector name -> start time listing the GPS start times
        of the segment to check for each detector.
    gps_end_times : dict
        Dictionary of detector name -> end time listing the GPS end times of
        the segment to check for each detector.
    pad_data : dict, optional
        Dictionary of detector name -> pad time to add to the beginning/end of
        the GPS start/end times before checking. A pad time for every detector
        in ``detectors`` must be given. Default (None) is to apply no pad to
        the times.
    err_on_missing_detectors : bool, optional
        If True, a ``NoValidDataError`` will be raised if any detector does not
        have continous valid data in its requested segment. Otherwise, the
        detector will not be included in the returned list of detectors with
        valid data. Default is False.
    \**kwargs :
        All other keyword arguments are passed to ``check_validtimes``.

    Returns
    -------
    dict :
        A dictionary of detector name -> valid times giving the detectors with
        valid data and their segments. If ``shift_to_valid`` was passed to
        ``check_validtimes`` this may not be the same as the input segments. If
        no valid times could be found for a detector (and
        ``err_on_missing_detectors`` is False), it will not be included in the
        returned dictionary.

    """
    if pad_data is None:
        pad_data = dict.fromkeys(detectors, 0)
    dets_with_data = {}
    for det in detectors:
        logger.info("Checking that %s has valid data in the requested segment", det)
        try:
            pad = pad_data[det]
            start, end = check_validtimes(
                det, gps_start_times[det] - pad, gps_end_times[det] + pad, **kwargs
            )
            dets_with_data[det] = (start + pad, end - pad)
        except NoValidDataError:
            if err_on_missing_detectors:
                raise
            logger.warning(
                "WARNING: Detector %s will not be used in "
                "the analysis, as it does not have "
                "continuous valid data that spans the "
                "segment [%d, %d).",
                det,
                gps_start_times[det] - pad,
                gps_end_times[det] + pad,
            )
    return dets_with_data


def least_valid_shift(
    validsegs, gps_start, gps_end, margin, max_shift, *, contain=None
):
    """
    Finds the smallest shift that puts a window on valid data.

    Shifts are whole seconds, tried in the order 0, -1, +1, -2, +2, ..., as
    in :py:func:`check_validtimes`.

    Parameters
    ----------
    validsegs : igwn_segments.segmentlist
        The valid times.
    gps_start : float
        The GPS start time of the window.
    gps_end : float
        The GPS end time of the window.
    margin : float
        The window widened by this many seconds on each side must lie
        within one valid segment.
    max_shift : int
        Shifts smaller than this in size are tried. The unshifted window is
        always tried.
    contain : tuple of float, optional
        If given, a (start, end) segment that the shifted window must
        contain.

    Returns
    -------
    int or None
        The shift, or None if no shift puts the window on valid data.

    """
    for size in range(max(int(max_shift), 1)):
        for shift in (-size, size) if size else (0,):
            start = gps_start + shift
            end = gps_end + shift
            if segment(start - margin, end + margin) not in validsegs:
                continue
            if contain is not None and not (start <= contain[0] and contain[1] <= end):
                continue
            return shift
    return None


def detectors_with_any_data(
    opts, detectors, shift_psd_times_to_valid=False, err_on_missing_detectors=False
):
    """
    Determines which detectors have data, allowing gaps in the data.

    The valid times come from the frame data (see
    :py:func:`valid_segments_from_frames`). For each detector:

    * If no data in its analysis segment are valid, the detector is not
      used. The analysis segment is ``gps_(start|end)_time`` in ``opts``, which
      includes the padding by ``psd-inverse-length / 2``.
    * The gaps in the analysis data, which are read with ``pad-data`` on each
      side, are returned. :py:func:`data_from_cli` fills them.
    * If PSD times are given, the PSD data, padded by ``pad-data`` and then by
      ``psd-gap-clearance``, must lie in one valid segment. If they do not
      and ``shift_psd_times_to_valid`` is set, the PSD times are moved by the
      smallest whole-second shift that puts them on valid data, up to the
      length of the padded PSD data. A PSD window that contained the analysis
      segment must still contain it, unless the analysis data have a gap. If
      no window is found, the detector is not used.
    * If no PSD times are given, the PSD is estimated from the analysis data,
      so a detector with a gap in its analysis data is not used.

    Parameters
    ----------
    opts : ArgumentParser parsed args
        The data options (the sort of thing returned by
        :py:func:`data_opts_from_config`).
    detectors : list of str
        Names of the detectors to check.
    shift_psd_times_to_valid : bool, optional
        Shift the PSD times onto valid data if needed. Default is False.
    err_on_missing_detectors : bool, optional
        If True, raise a ``NoValidDataError`` if a detector cannot be used.
        Otherwise, a warning is logged and the detector is not returned.
        Default is False.

    Returns
    -------
    gaps : dict
        Dictionary of detector name -> ``igwn_segments.segmentlist`` of the
        gaps in its analysis data, for the detectors that can be used.
    psd_times : dict
        Dictionary of detector name -> (start, end) GPS times to use for PSD
        estimation, for the detectors that can be used. Empty if no PSD times
        are given.

    """
    use_psd_times = bool(opts.psd_start_time and opts.psd_end_time)
    gaps = {}
    psd_times = {}
    for det in detectors:
        logger.info("Checking that %s has data in the requested segment", det)
        pad = opts.pad_data[det]
        start = opts.gps_start_time[det]
        end = opts.gps_end_time[det]
        read = segment(start - pad, end + pad)
        span = read
        if use_psd_times:
            psd_start = opts.psd_start_time[det]
            psd_end = opts.psd_end_time[det]
            margin = pad + opts.psd_gap_clearance[det]
            max_shift = (
                int(psd_end - psd_start + 2 * pad) if shift_psd_times_to_valid else 0
            )
            span = segment(
                min(span[0], psd_start - margin - max_shift),
                max(span[1], psd_end + margin + max_shift),
            )
        validsegs = valid_segments_from_frames(opts, det, span[0], span[1])
        problem = None
        if not abs(validsegs & segmentlist([segment(start, end)])):
            problem = f"it has no data in the segment [{start}, {end})"
        else:
            det_gaps = (segmentlist([read]) - validsegs).coalesce()
            if use_psd_times:
                holds = psd_start <= start and end <= psd_end
                shift = least_valid_shift(
                    validsegs,
                    psd_start,
                    psd_end,
                    margin,
                    max_shift,
                    contain=(start, end) if holds and not det_gaps else None,
                )
                if shift is None:
                    problem = (
                        f"no PSD segment near [{psd_start}, {psd_end}) is "
                        f"{margin} s clear of every gap"
                    )
                elif shift:
                    logger.info(
                        "Shifting %s PSD segment by %d s to avoid gaps", det, shift
                    )
            elif det_gaps:
                problem = (
                    "its analysis data have a gap, and no PSD segment is given "
                    "to estimate the PSD from"
                )
        if problem is not None:
            if err_on_missing_detectors:
                raise NoValidDataError(f"Detector {det} cannot be used: {problem}")
            logger.warning(
                "WARNING: Detector %s will not be used in the analysis, as %s.",
                det,
                problem,
            )
            continue
        for gap in det_gaps:
            logger.info(
                "%s analysis data have a gap from %.3f to %.3f, which will "
                "be filled with zeros",
                det,
                gap[0],
                gap[1],
            )
        gaps[det] = det_gaps
        if use_psd_times:
            psd_times[det] = (psd_start + shift, psd_end + shift)
    return gaps, psd_times


def check_for_nans(strain_dict):
    """
    Checks if any data in a dictionary of strains has NaNs.

    If any NaNs are found, a ``ValueError`` is raised.

    Parameters
    ----------
    strain_dict : dict
        Dictionary of detectors ->
        :py:class:`pycbc.types.timeseries.TimeSeries`.

    """
    for det, ts in strain_dict.items():
        if numpy.isnan(ts.numpy()).any():
            raise ValueError(f"NaN found in strain from {det}")


def data_opts_from_config(cp, section, filter_flow):
    """
    Loads data options from a section in a config file.

    Parameters
    ----------
    cp : WorkflowConfigParser
        Config file to read.
    section : str
        The section to read. All options in the section will be loaded as-if
        they wre command-line arguments.
    filter_flow : dict
        Dictionary of detectors -> inner product low frequency cutoffs.
        If a `data-conditioning-low-freq` cutoff wasn't provided for any
        of the detectors, these values will be used. Otherwise, the
        data-conditioning-low-freq must be less than the inner product cutoffs.
        If any are not, a ``ValueError`` is raised.

    Returns
    -------
    opts : parsed argparse.ArgumentParser
        An argument parser namespace that was constructed as if the options
        were specified on the command line.

    """
    # convert the section options into a command-line options
    optstr = cp.section_to_cli(section)
    # create a fake parser to parse them
    parser = create_data_parser()
    # parse the options
    opts = parser.parse_args(optstr.split())
    # figure out the times to use
    logger.info("Determining analysis times to use")
    opts.trigger_time = int(opts.trigger_time)
    gps_start = opts.analysis_start_time.copy()
    gps_end = opts.analysis_end_time.copy()
    for det in opts.instruments:
        gps_start[det] += opts.trigger_time
        gps_end[det] += opts.trigger_time
        if opts.psd_inverse_length[det] is not None:
            pad = int(numpy.ceil(opts.psd_inverse_length[det] / 2))
            logger.info(
                "Padding %s analysis start and end times by %d "
                "(= psd-inverse-length/2) seconds to "
                "account for PSD wrap around effects.",
                det,
                pad,
            )
        else:
            pad = 0
        gps_start[det] -= pad
        gps_end[det] += pad
        if opts.psd_start_time[det] is not None:
            opts.psd_start_time[det] += opts.trigger_time
        if opts.psd_end_time[det] is not None:
            opts.psd_end_time[det] += opts.trigger_time
    opts.gps_start_time = gps_start
    opts.gps_end_time = gps_end
    # check for the frequencies
    low_freq_cutoff = filter_flow.copy()
    if opts.low_frequency_cutoff:
        # add in any missing detectors
        low_freq_cutoff.update(
            {
                det: opts.low_frequency_cutoff[det]
                for det in opts.instruments
                if opts.low_frequency_cutoff[det] is not None
            }
        )
        # make sure the data conditioning low frequency cutoff is < than
        # the matched filter cutoff
        if any(low_freq_cutoff[det] > filter_flow[det] for det in filter_flow):
            raise ValueError(
                "data conditioning low frequency cutoff must "
                "be less than the filter low frequency "
                "cutoff"
            )
    opts.low_frequency_cutoff = low_freq_cutoff

    # verify options are sane
    verify_psd_options_multi_ifo(opts, parser, opts.instruments)
    verify_strain_options_multi_ifo(opts, parser, opts.instruments)
    return opts


def data_from_cli(
    opts,
    check_for_valid_times=False,
    shift_psd_times_to_valid=False,
    err_on_missing_detectors=False,
    allow_data_gaps=False,
):
    """
    Loads the data needed for a model from the given command-line options.

    Gates specifed on the command line are also applied.

    Parameters
    ----------
    opts : ArgumentParser parsed args
        Argument options parsed from a command line string (the sort of thing
        returned by `parser.parse_args`).
    check_for_valid_times : bool, optional
        Check that valid data exists in the requested gps times. Default is
        False.
    shift_psd_times_to_valid : bool, optional
        If estimating the PSD from data, shift the PSD times to a valid
        segment if needed. Default is False.
    err_on_missing_detectors : bool, optional
        Raise a NoValidDataError if any detector does not have valid data.
        Otherwise, a warning is printed, and that detector is skipped.
    allow_data_gaps : bool, optional
        Keep a detector that has some, but not all, of its analysis data, and
        fill the gaps in its analysis data with zeros, as described in
        :py:func:`detectors_with_any_data`. The data are tapered over
        ``gap-taper-duration`` seconds on each side of a gap, and the filled
        stretches are stored in the ``filled_gaps`` attribute of each
        detector's strain. Needs ``check_for_valid_times`` and the
        ``frames`` DQ source. Default is False.

    Returns
    -------
    strain_dict : dict
        Dictionary of detectors -> time series strain.
    psd_strain_dict : dict or None
        If ``opts.psd_(start|end)_time`` were set, a dctionary of
        detectors -> time series data to use for PSD estimation. Otherwise,
        ``None``.

    """
    # get gates to apply
    gates = gates_from_cli(opts)
    psd_gates = psd_gates_from_cli(opts)

    if allow_data_gaps:
        if not check_for_valid_times or opts.dq_source != "frames":
            raise ValueError(
                "Allowing data gaps needs check-for-valid-times and dq-source = frames"
            )
        return _data_with_gaps_from_cli(
            opts,
            gates,
            psd_gates,
            shift_psd_times_to_valid=shift_psd_times_to_valid,
            err_on_missing_detectors=err_on_missing_detectors,
        )

    # get strain time series
    instruments = opts.instruments

    # validate times
    if check_for_valid_times:
        dets_with_data = detectors_with_valid_data(
            instruments,
            opts.gps_start_time,
            opts.gps_end_time,
            pad_data=opts.pad_data,
            err_on_missing_detectors=err_on_missing_detectors,
            shift_to_valid=False,
            segment_name=opts.dq_segment_name,
            source=opts.dq_source,
            server=opts.dq_server,
            veto_definer=opts.veto_definer,
            strain_opts=opts,
        )
        # reset instruments to only be those with valid data
        instruments = list(dets_with_data.keys())

    strain_dict = strain_from_cli_multi_ifos(opts, instruments, precision="double")
    # apply gates if not waiting to overwhiten
    if not opts.gate_overwhitened:
        strain_dict = apply_gates_to_td(strain_dict, gates)

    # check that there aren't nans in the data
    check_for_nans(strain_dict)

    # get strain time series to use for PSD estimation
    # if user has not given the PSD time options then use same data as analysis
    if opts.psd_start_time and opts.psd_end_time:
        logger.info("Will generate a different time series for PSD estimation")
        if check_for_valid_times:
            psd_times = detectors_with_valid_data(
                instruments,
                opts.psd_start_time,
                opts.psd_end_time,
                pad_data=opts.pad_data,
                err_on_missing_detectors=err_on_missing_detectors,
                shift_to_valid=shift_psd_times_to_valid,
                segment_name=opts.dq_segment_name,
                source=opts.dq_source,
                server=opts.dq_server,
                veto_definer=opts.veto_definer,
                strain_opts=opts,
            )
            # remove detectors from the strain dict that did not have valid
            # times for PSD estimation
            for det in set(strain_dict.keys()) - set(psd_times.keys()):
                _ = strain_dict.pop(det)
            # reset instruments to only be those with valid data
            instruments = list(psd_times.keys())
        else:
            psd_times = {
                det: (opts.psd_start_time[det], opts.psd_end_time[det])
                for det in instruments
            }
        psd_strain_dict = {}
        for det, (psd_start, psd_end) in psd_times.items():
            opts.gps_start_time = psd_start
            opts.gps_end_time = psd_end
            psd_strain_dict.update(
                strain_from_cli_multi_ifos(opts, [det], precision="double")
            )
        # apply any gates
        logger.info("Applying gates to PSD data")
        psd_strain_dict = apply_gates_to_td(psd_strain_dict, psd_gates)
        # check that there aren't nans in the psd data
        check_for_nans(psd_strain_dict)
    elif opts.psd_start_time or opts.psd_end_time:
        raise ValueError("Must give psd-start-time and psd-end-time")
    else:
        psd_strain_dict = None

    # check that we have data left to analyze
    if instruments == []:
        raise NoValidDataError(
            "No valid data could be found in any of the requested instruments."
        )

    return strain_dict, psd_strain_dict


def _data_with_gaps_from_cli(
    opts, gates, psd_gates, shift_psd_times_to_valid, err_on_missing_detectors
):
    """
    Loads the data as :py:func:`data_from_cli` does, allowing gaps in the
    analysis data.
    """
    if bool(opts.psd_start_time) != bool(opts.psd_end_time):
        raise ValueError("Must give psd-start-time and psd-end-time")
    gaps, psd_times = detectors_with_any_data(
        opts,
        opts.instruments,
        shift_psd_times_to_valid=shift_psd_times_to_valid,
        err_on_missing_detectors=err_on_missing_detectors,
    )
    if not gaps:
        raise NoValidDataError(
            "No valid data could be found in any of the requested instruments."
        )
    strain_dict = {}
    for det in gaps:
        strain_dict.update(
            strain_from_cli_multi_ifos(
                opts,
                [det],
                precision="double",
                gap_taper=opts.gap_taper_duration[det],
            )
        )
    if not opts.gate_overwhitened:
        strain_dict = apply_gates_to_td(strain_dict, gates)
    check_for_nans(strain_dict)

    psd_strain_dict = None
    if psd_times:
        logger.info("Will generate a different time series for PSD estimation")
        psd_opts = copy.copy(opts)
        psd_strain_dict = {}
        for det, (psd_start, psd_end) in psd_times.items():
            psd_opts.gps_start_time = psd_start
            psd_opts.gps_end_time = psd_end
            psd_strain_dict.update(
                strain_from_cli_multi_ifos(psd_opts, [det], precision="double")
            )
        logger.info("Applying gates to PSD data")
        psd_strain_dict = apply_gates_to_td(psd_strain_dict, psd_gates)
        check_for_nans(psd_strain_dict)
    return strain_dict, psd_strain_dict


def fd_data_from_strain_dict(opts, strain_dict, psd_strain_dict=None):
    """
    Converts a dictionary of time series to the frequency domain, and gets
    the PSDs.

    Parameters
    ----------
    opts : ArgumentParser parsed args
        Argument options parsed from a command line string (the sort of thing
        returned by `parser.parse_args`).
    strain_dict : dict
        Dictionary of detectors -> time series data.
    psd_strain_dict : dict, optional
        Dictionary of detectors -> time series data to use for PSD estimation.
        If not provided, will use the ``strain_dict``. This is
        ignored if ``opts.psd_estimation`` is not set. See
        :py:func:`pycbc.psd.psd_from_cli_multi_ifos` for details.

    Returns
    -------
    stilde_dict : dict
        Dictionary of detectors -> frequency series data.
    psd_dict : dict
        Dictionary of detectors -> frequency-domain PSDs.

    """
    # FFT strain and save each of the length of the FFT, delta_f, and
    # low frequency cutoff to a dict
    stilde_dict = {}
    length_dict = {}
    delta_f_dict = {}
    for det, tsdata in strain_dict.items():
        stilde_dict[det] = tsdata.to_frequencyseries()
        length_dict[det] = len(stilde_dict[det])
        delta_f_dict[det] = stilde_dict[det].delta_f

    if psd_strain_dict is None:
        psd_strain_dict = strain_dict

    # set the PSD low frequency cutoff
    if opts.psd_low_frequency_cutoff in (None, {}):
        lfs = opts.low_frequency_cutoff
    else:
        lfs = opts.psd_low_frequency_cutoff

    # get PSD as frequency series
    psd_dict = psd_from_cli_multi_ifos(
        opts,
        length_dict,
        delta_f_dict,
        lfs,
        list(psd_strain_dict.keys()),
        strain_dict=psd_strain_dict,
        precision="double",
    )

    return stilde_dict, psd_dict


def gate_overwhitened_data(stilde_dict, psd_dict, gates):
    """
    Applies gates to overwhitened data.

    Parameters
    ----------
    stilde_dict : dict
        Dictionary of detectors -> frequency series data to apply the gates to.
    psd_dict : dict
        Dictionary of detectors -> PSD to use for overwhitening.
    gates : dict
        Dictionary of detectors -> gates.

    Returns
    -------
    dict :
        Dictionary of detectors -> frequency series data with the gates
        applied after overwhitening. The returned data is not overwhitened.

    """
    logger.info("Applying gates to overwhitened data")
    # overwhiten the data
    out = {}
    for det in gates:
        out[det] = stilde_dict[det] / psd_dict[det]
    # now apply the gate
    out = apply_gates_to_fd(out, gates)
    # now unwhiten
    for det in gates:
        out[det] *= psd_dict[det]
    return out
