# Copyright (C) 2015  Alex Nitz, Josh Willis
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
# GPU kernel notation (N is the correlation length passed to the kernels,
# BS a block size).
import numpy
import pycuda.driver
import pycuda.gpuarray
from mako.template import Template
from pycuda.compiler import SourceModule
from pycuda.elementwise import ElementwiseKernel
from pycuda.tools import context_dependent_memoize, dtype_to_ctype


@context_dependent_memoize
def get_accum_diff_sq_kernel(dtype_x, dtype_z):
    return ElementwiseKernel(
        f"{dtype_to_ctype(dtype_x)} *x,  {dtype_to_ctype(dtype_z)} *z",
        "x[i] += norm(z[i]) ",
        "chisq_accum",
    )


def chisq_accum_bin(chisq, q):
    krnl = get_accum_diff_sq_kernel(chisq.dtype, q.dtype)
    krnl(chisq.data, q.data)


chisqkernel = Template("""
#include <stdio.h>
__global__ void power_chisq_at_points_${NP}(
                                      %if fuse:
                                          float2* htilde,
                                          float2* stilde,
                                      %else:
                                          float2* corr,
                                      %endif
                                      float2* outc, unsigned int N,
                                      %for p in range(NP):
                                        float phase${p},
                                      %endfor
                                      unsigned int* kmin,
                                      unsigned int* kmax,
                                      unsigned int* bv,
                                      unsigned int nbins){
    __shared__ unsigned int s;
    __shared__ unsigned int e;
    __shared__ float2 chisq[${NT} * ${NP}];

    // load integration boundaries (might not be bin boundaries if bin is large)
    if (threadIdx.x == 0){
        s = kmin[blockIdx.x];
        e = kmax[blockIdx.x];
    }

    % for p in range(NP):
        chisq[threadIdx.x + ${NT*p}].x = 0;
        chisq[threadIdx.x + ${NT*p}].y = 0;
    % endfor
    __syncthreads();

    // calculate the chisq integral for each thread
    // sliding reduction for each thread from s, e
    for (int i = threadIdx.x + s; i < e; i += blockDim.x){
        float re, im;

        %if fuse:
            float2 qt, st, ht;
            st = stilde[i];
            ht = htilde[i];
            qt.x = ht.x * st.x + ht.y * st.y;
            qt.y = ht.x * st.y - ht.y * st.x;
        %else:
            float2 qt = corr[i];
        %endif

        %for p in range(NP):
            sincosf(phase${p} * i, &im, &re);
            chisq[threadIdx.x + ${NT*p}].x += re * qt.x - im * qt.y;
            chisq[threadIdx.x + ${NT*p}].y += im * qt.x + re * qt.y;
        %endfor
    }

    float x, y, x2, y2;
    // logarithmic reduction within thread block
    for (int j=${NT} / 2; j>=1; j/=2){
        if (threadIdx.x <j){
            %for p in range(NP):
                __syncthreads();
                x = chisq[threadIdx.x + ${NT*p}].x;
                y = chisq[threadIdx.x + ${NT*p}].y;
                x2 = chisq[threadIdx.x + j + ${NT*p}].x;
                y2 = chisq[threadIdx.x + j + ${NT*p}].y;
                 __syncthreads();
                chisq[threadIdx.x + ${NT*p}].x = x + x2;
                chisq[threadIdx.x + ${NT*p}].y = y + y2;
            %endfor
        }
    }

    if (threadIdx.x == 0){
        % for p in range(NP):
            atomicAdd(&outc[bv[blockIdx.x] + nbins * ${p}].x, chisq[0 + ${NT*p}].x);
            atomicAdd(&outc[bv[blockIdx.x] + nbins * ${p}].y, chisq[0 + ${NT*p}].y);
        % endfor
    }

}
""")

chisqkernel_pow2 = Template("""
#include <stdio.h>
#include <stdint.h> // For uint64_t
__global__ void power_chisq_at_points_${NP}_pow2(
                                      %if fuse:
                                          float2* htilde,
                                          float2* stilde,
                                      %else:
                                          float2* corr,
                                      %endif
                                      float2* outc, unsigned int N,
                                      %for p in range(NP):
                                        unsigned int points${p},
                                      %endfor
                                      unsigned int* kmin,
                                      unsigned int* kmax,
                                      unsigned int* bv,
                                      unsigned int nbins){
    __shared__ unsigned int s;
    __shared__ unsigned int e;
    __shared__ float2 chisq[${NT} * ${NP}];
    float twopi = 6.283185307179586f;
    uint64_t NN;

    NN = (uint64_t) N;

    // load integration boundaries (might not be bin boundaries if bin is large)
    if (threadIdx.x == 0){
        s = kmin[blockIdx.x];
        e = kmax[blockIdx.x];
    }

    % for p in range(NP):
        chisq[threadIdx.x + ${NT*p}].x = 0;
        chisq[threadIdx.x + ${NT*p}].y = 0;
    % endfor
    __syncthreads();

    // calculate the chisq integral for each thread
    // sliding reduction for each thread from s, e
    for (int i = threadIdx.x + s; i < e; i += blockDim.x){
        float re, im;

        %if fuse:
            float2 qt, st, ht;
            st = stilde[i];
            ht = htilde[i];
            qt.x = ht.x * st.x + ht.y * st.y;
            qt.y = ht.x * st.y - ht.y * st.x;
        %else:
            float2 qt = corr[i];
        %endif

        %for p in range(NP):
            uint64_t prod${p} = points${p} * i;
            unsigned int k${p} = (unsigned int) (prod${p}&(NN-1));
            float phase${p} = twopi * k${p}/((float) N);
            __sincosf(phase${p}, &im, &re);
            chisq[threadIdx.x + ${NT*p}].x += re * qt.x - im * qt.y;
            chisq[threadIdx.x + ${NT*p}].y += im * qt.x + re * qt.y;
        %endfor
    }

    float x, y, x2, y2;
    // logarithmic reduction within thread block
    for (int j=${NT} / 2; j>=1; j/=2){
        if (threadIdx.x <j){
            %for p in range(NP):
                __syncthreads();
                x = chisq[threadIdx.x + ${NT*p}].x;
                y = chisq[threadIdx.x + ${NT*p}].y;
                x2 = chisq[threadIdx.x + j + ${NT*p}].x;
                y2 = chisq[threadIdx.x + j + ${NT*p}].y;
                 __syncthreads();
                chisq[threadIdx.x + ${NT*p}].x = x + x2;
                chisq[threadIdx.x + ${NT*p}].y = y + y2;
            %endfor
        }
    }

    if (threadIdx.x == 0){
        % for p in range(NP):
            atomicAdd(&outc[bv[blockIdx.x] + nbins * ${p}].x, chisq[0 + ${NT*p}].x);
            atomicAdd(&outc[bv[blockIdx.x] + nbins * ${p}].y, chisq[0 + ${NT*p}].y);
        % endfor
    }

}
""")

_pchisq_cache = {}


def get_pchisq_fn(npoints, fuse_correlate=False):
    if npoints not in _pchisq_cache:
        nt = 256
        mod = SourceModule(chisqkernel.render(NT=nt, NP=npoints, fuse=fuse_correlate))
        fn = mod.get_function(f"power_chisq_at_points_{npoints}")
        if fuse_correlate:
            fn.prepare("PPPI" + "f" * npoints + "PPPI")
        else:
            fn.prepare("PPI" + "f" * npoints + "PPPI")
        _pchisq_cache[npoints] = (fn, nt)
    return _pchisq_cache[npoints]


_pchisq_cache_pow2 = {}


def get_pchisq_fn_pow2(npoints, fuse_correlate=False):
    if npoints not in _pchisq_cache_pow2:
        nt = 256
        mod = SourceModule(
            chisqkernel_pow2.render(NT=nt, NP=npoints, fuse=fuse_correlate)
        )
        fn = mod.get_function(f"power_chisq_at_points_{npoints}_pow2")
        if fuse_correlate:
            fn.prepare("PPPI" + "I" * npoints + "PPPI")
        else:
            fn.prepare("PPI" + "I" * npoints + "PPPI")
        _pchisq_cache_pow2[npoints] = (fn, nt)
    return _pchisq_cache_pow2[npoints]


def get_cached_bin_layout(bins):
    bv, kmin, kmax = [], [], []
    for i in range(len(bins) - 1):
        s, e = bins[i], bins[i + 1]
        BS = 4096
        if (e - s) < BS:
            bv.append(i)
            kmin.append(s)
            kmax.append(e)
        else:
            k = list(numpy.arange(s, e, BS / 2))
            kmin += k
            kmax += [*k[1:], e]
            bv += [i] * len(k)
    bv = pycuda.gpuarray.to_gpu_async(numpy.array(bv, dtype=numpy.uint32))
    kmin = pycuda.gpuarray.to_gpu_async(numpy.array(kmin, dtype=numpy.uint32))
    kmax = pycuda.gpuarray.to_gpu_async(numpy.array(kmax, dtype=numpy.uint32))
    return kmin, kmax, bv


def shift_sum_points(num, N, arg_tuple):
    fuse = False

    fn, nt = get_pchisq_fn(num, fuse_correlate=fuse)
    corr, outp, phase, npoints, nb, N, kmin, kmax, bv, nbins = arg_tuple
    args = [(nb, 1), (nt, 1, 1)]
    if fuse:
        args += [corr.htilde.data.gpudata, corr.stilde.data.gpudata]
    else:
        args += [corr.data.gpudata]
    args += [
        outp.gpudata,
        N,
        *phase[0:num],
        kmin.gpudata,
        kmax.gpudata,
        bv.gpudata,
        nbins,
    ]
    fn.prepared_call(*args)
    outp = outp[num * nbins :]
    phase = phase[num:]
    npoints -= num
    return outp, phase, npoints


def shift_sum_points_pow2(num, arg_tuple):
    fuse = False

    fn, nt = get_pchisq_fn_pow2(num, fuse_correlate=fuse)

    corr, outp, points, npoints, nb, N, kmin, kmax, bv, nbins = arg_tuple
    args = [(nb, 1), (nt, 1, 1)]
    if fuse:
        args += [corr.htilde.data.gpudata, corr.stilde.data.gpudata]
    else:
        args += [corr.data.gpudata]
    args += [
        outp.gpudata,
        N,
        *points[0:num],
        kmin.gpudata,
        kmax.gpudata,
        bv.gpudata,
        nbins,
    ]
    fn.prepared_call(*args)
    outp = outp[num * nbins :]
    points = points[num:]
    npoints -= num
    return outp, points, npoints


_pow2_cache = {}


def get_cached_pow2(N):
    if N not in _pow2_cache:
        _pow2_cache[N] = not (N & (N - 1))
    return _pow2_cache[N]


def shift_sum(corr, points, bins, weights=None):
    kmin, kmax, bv = get_cached_bin_layout(bins)
    nb = len(kmin)
    N = numpy.uint32(len(corr))
    is_pow2 = get_cached_pow2(N)
    nbins = numpy.uint32(len(bins) - 1)
    outc = pycuda.gpuarray.zeros((len(points), nbins), dtype=numpy.complex64)
    outp = outc.reshape(nbins * len(points))
    npoints = len(points)

    if is_pow2:
        lpoints = points.tolist()
        while npoints > 0:
            cargs = (corr, outp, lpoints, npoints, nb, N, kmin, kmax, bv, nbins)

            if npoints >= 4:
                outp, lpoints, npoints = shift_sum_points_pow2(4, cargs)
            elif npoints >= 3:
                outp, lpoints, npoints = shift_sum_points_pow2(3, cargs)
            elif npoints >= 2:
                outp, lpoints, npoints = shift_sum_points_pow2(2, cargs)
            elif npoints == 1:
                outp, lpoints, npoints = shift_sum_points_pow2(1, cargs)
    else:
        phase = [numpy.float32(p * 2.0 * numpy.pi / N) for p in points]
        while npoints > 0:
            cargs = (corr, outp, phase, npoints, nb, N, kmin, kmax, bv, nbins)

            if npoints >= 4:
                outp, phase, npoints = shift_sum_points(4, cargs)  # pylint:disable=no-value-for-parameter
            elif npoints >= 3:
                outp, phase, npoints = shift_sum_points(3, cargs)  # pylint:disable=no-value-for-parameter
            elif npoints >= 2:
                outp, phase, npoints = shift_sum_points(2, cargs)  # pylint:disable=no-value-for-parameter
            elif npoints == 1:
                outp, phase, npoints = shift_sum_points(1, cargs)  # pylint:disable=no-value-for-parameter

    o = outc.get()
    power = (o.conj() * o).real
    if weights is not None:
        power = power * weights
    return power.sum(axis=1)
