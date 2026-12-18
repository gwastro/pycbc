# Copyright (C) 2012  Alex Nitz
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
import logging

import numpy as np

from pycbc import opt

from .eventmgr import _BaseThresholdCluster
from .simd_threshold_cython import parallel_thresh_cluster, parallel_threshold

logger = logging.getLogger(__name__)

l2_cache_size = opt.get_l2_cache_size()
if l2_cache_size is not None:
    default_segsize = l2_cache_size // np.dtype("complex64").itemsize
else:
    # Seems to work for Sandy Bridge/Ivy Bridge/Haswell, for now?
    default_segsize = 32768


def threshold_numpy(series, value):
    arr = series.data
    locs = np.where(arr.real**2 + arr.imag**2 > value**2)[0]
    vals = arr[locs]
    return locs, vals


outl = None
outv = None
count = None


def threshold_inline(series, value):
    arr = np.array(series.data, copy=False, dtype=np.complex64)
    global outl, outv, count
    if outl is None or len(outl) < len(series):
        outl = np.zeros(len(series), dtype=np.uint32)
        outv = np.zeros(len(series), dtype=np.complex64)
        count = np.zeros(1, dtype=np.uint32)

    n = len(series)
    threshold = value**2.0
    parallel_threshold(n, arr, outv, outl, count, threshold)
    num = count[0]
    if num > 0:
        return outl[0:num], outv[0:num]
    return np.array([], np.uint32), np.array([], np.float32)


# threshold_numpy can also be used here, but for now we use the inline code
# in all instances. Not sure why we're defining threshold *and* threshold_only
# but we are, and I'm not going to change this at this point.
threshold = threshold_inline
threshold_only = threshold_inline


class CPUThresholdCluster(_BaseThresholdCluster):
    def __init__(self, series):
        self.series = np.array(series.data, copy=False, dtype=np.complex64)
        self.slen = np.uint32(len(series))
        self.outv = np.zeros(self.slen, np.complex64)
        self.outl = np.zeros(self.slen, np.uint32)
        self.segsize = np.uint32(default_segsize)

    def threshold_and_cluster(self, threshold, window):
        self.count = parallel_thresh_cluster(
            self.series,
            self.slen,
            self.outv,
            self.outl,
            np.float32(threshold),
            np.uint32(window),
            self.segsize,
        )
        if self.count > 0:
            return self.outv[0 : self.count], self.outl[0 : self.count]
        return np.array([], dtype=np.complex64), np.array([], dtype=np.uint32)


def _threshold_cluster_factory(series):  # noqa: ARG001
    return CPUThresholdCluster
