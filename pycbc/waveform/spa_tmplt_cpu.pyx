#  Copyright (C) 2013 Alex Nitz
#
#  This program is free software you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation either version 2 of the License, or
#  (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU General Public License for more details.
#
#  You should have received a copy of the GNU General Public License
#  along with with program see the file COPYING. If not, write to the
#  Free Software Foundation, Inc., 59 Temple Place, Suite 330, Boston,
#  MA  02111-1307  USA
cimport cython
cimport numpy
from cython.parallel cimport prange
from libc.math cimport cbrt, log, logf, sqrtf
import numpy
from pycbc.scheme import mgr as _scheme_mgr
from pycbc.types import FrequencySeries, float32
from pycbc.waveform.spa_tmplt import spa_tmplt_precondition

# Minimum sample count to engage OpenMP parallelization so tiny templates
# incur zero thread fork/join overhead.
cdef Py_ssize_t _OMP_INLINE_THRESHOLD = 16384
cdef Py_ssize_t _OMP_SEQ_THRESHOLD = 4096

# Declared in a C++ verbatim block so it is implicitly noexcept and
# nogil-callable across both Cython 0.29.21+ and Cython 3.x with zero warnings.
cdef extern from *:
    """
    #include <cmath>
    #ifndef M_PI
    #define M_PI 3.14159265358979323846
    #endif
    #ifndef M_PI_2
    #define M_PI_2 1.57079632679489661923
    #endif
    #ifndef M_PI_4
    #define M_PI_4 0.78539816339744830962
    #endif

    static inline void _spa_bin_kernel(
        float v,
        float logv,
        float amp,
        float pfaN,
        float pfa2,
        float pfa3,
        float pfa4,
        float pfa5,
        float pfl5,
        float pfa6_adj,
        float pfl6,
        float pfa7,
        float* out_re,
        float* out_im
    ) {
        const float pi = (float)M_PI;
        const float pi_2 = (float)M_PI_2;
        const float pi_4 = (float)M_PI_4;
        const float two_pi = (float)(2.0 * M_PI);
        const float inv_two_pi = (float)(1.0 / (2.0 * M_PI));
        const float c1 = 1.273239545f;
        const float c2 = 0.405284735f;
        const float c3 = 0.225f;

        float v2 = v * v;
        float v5 = v2 * v2 * v;

        float phasing = pfa7 * v;
        phasing = (phasing + pfa6_adj + pfl6 * logv) * v;
        phasing = (phasing + pfa5 + pfl5 * logv) * v;
        phasing = (phasing + pfa4) * v;
        phasing = (phasing + pfa3) * v;
        phasing = (phasing + pfa2) * v2 + 1.0f;

        phasing = phasing * pfaN / v5 - pi_4;
        phasing -= std::nearbyintf(phasing * inv_two_pi) * two_pi;

        float sinp = c1 * phasing - c2 * phasing * std::fabs(phasing);
        sinp = c3 * (sinp * std::fabs(sinp) - sinp) + sinp;

        phasing += pi_2;
        if (phasing > pi) {
            phasing -= two_pi;
        }

        float cosp = c1 * phasing - c2 * phasing * std::fabs(phasing);
        cosp = c3 * (cosp * std::fabs(cosp) - cosp) + cosp;

        out_re[0] = cosp * amp;
        out_im[0] = -sinp * amp;
    }
    """
    void _spa_bin_kernel(
        float v,
        float logv,
        float amp,
        float pfaN,
        float pfa2,
        float pfa3,
        float pfa4,
        float pfa5,
        float pfl5,
        float pfa6_adj,
        float pfl6,
        float pfa7,
        float* out_re,
        float* out_im,
    ) nogil


cdef inline int _get_num_threads():
    cdef int nthreads = 1
    state = getattr(_scheme_mgr, "state", None)
    if state is not None:
        nthreads = int(getattr(state, "num_threads", 1))
    if nthreads < 1:
        nthreads = 1
    return nthreads


# Precompute cbrt(f) ###########################################################

def cbrt_lookup(vmax, delta):
    vec = numpy.arange(0, vmax*1.2, delta)
    return FrequencySeries(vec**(1.0/3.0), delta_f=delta).astype(float32)

_cbrt_vec = None

def get_cbrt(vmax, delta):
    global _cbrt_vec
    if _cbrt_vec is None or (_cbrt_vec.delta_f != delta) or (len(_cbrt_vec) < int(vmax/delta)):
        _cbrt_vec = cbrt_lookup(vmax, delta)
    return _cbrt_vec

# Precompute log(v) ############################################################

def logv_lookup(vmax, delta):
    vec = numpy.arange(0, vmax*1.2, delta)
    vec[1:len(vec)] = numpy.log(vec[1:len(vec)])
    return FrequencySeries(vec, delta_f=delta).astype(float32)

_logv_vec = None

def get_log(vmax, delta):
    global _logv_vec
    if _logv_vec is None or (_logv_vec.delta_f != delta) or (len(_logv_vec) < int(vmax/delta)):
        _logv_vec = logv_lookup(vmax, delta)
    return _logv_vec


@cython.wraparound(False)
@cython.boundscheck(False)
@cython.cdivision(True)
cdef void spa_tmplt_inline(float piM, float pfaN,
                           float pfa2, float pfa3,
                           float pfa4, float pfa5,
                           float pfl5, float pfa6,
                           float pfl6, float pfa7,
                           float ampc, Py_ssize_t kmin,
                           numpy.ndarray[numpy.float32_t, ndim=1] _logv_vec,
                           numpy.ndarray[numpy.float32_t, ndim=1] _cbrt_vec,
                           numpy.ndarray[numpy.float32_t, ndim=1] _kfac,
                           numpy.ndarray[numpy.complex64_t, ndim=1] _htilde,
                           ) except *:
    cdef Py_ssize_t xmax = _htilde.shape[0]
    if xmax <= 0:
        return
    if (
        kmin < 0
        or _kfac.shape[0] < xmax
        or _cbrt_vec.shape[0] < kmin + xmax
        or _logv_vec.shape[0] < kmin + xmax
    ):
        raise ValueError("Input precomputed arrays are too short for htilde/kmin")

    cdef double piM13_d = cbrt(<double>piM)
    cdef float piM13 = <float>piM13_d
    cdef float logpiM13 = <float>log(piM13_d)
    cdef float pfa6_adj = <float>(<double>pfa6 + <double>pfl6 * log(4.0))
    cdef float inv3 = <float>(1.0 / 3.0)
    cdef int nthreads = _get_num_threads()
    cdef Py_ssize_t i
    cdef float v, logv, amp, re_val, im_val

    cdef float* htilde_f
    cdef float* kfac
    cdef float* cbrt_vec
    cdef float* logv_vec

    cdef const float[:] logv_mv
    cdef const float[:] cbrt_mv
    cdef const float[:] kfac_mv
    cdef float complex[:] htilde_mv

    if (
        _htilde.flags.c_contiguous
        and _kfac.flags.c_contiguous
        and _cbrt_vec.flags.c_contiguous
        and _logv_vec.flags.c_contiguous
    ):
        htilde_f = <float*>&_htilde[0]
        kfac = &_kfac[0]
        cbrt_vec = &_cbrt_vec[kmin]
        logv_vec = &_logv_vec[kmin]

        if nthreads > 1 and xmax >= _OMP_INLINE_THRESHOLD:
            for i in prange(xmax, nogil=True, schedule="static", num_threads=nthreads):
                v = piM13 * cbrt_vec[i]
                logv = logv_vec[i] * inv3 + logpiM13
                amp = ampc * kfac[i]
                _spa_bin_kernel(
                    v, logv, amp,
                    pfaN, pfa2, pfa3, pfa4, pfa5, pfl5, pfa6_adj, pfl6, pfa7,
                    &htilde_f[2 * i], &htilde_f[2 * i + 1],
                )
        else:
            with nogil:
                for i in range(xmax):
                    v = piM13 * cbrt_vec[i]
                    logv = logv_vec[i] * inv3 + logpiM13
                    amp = ampc * kfac[i]
                    _spa_bin_kernel(
                        v, logv, amp,
                        pfaN, pfa2, pfa3, pfa4, pfa5, pfl5, pfa6_adj, pfl6, pfa7,
                        &htilde_f[2 * i], &htilde_f[2 * i + 1],
                    )
    else:
        logv_mv = _logv_vec
        cbrt_mv = _cbrt_vec
        kfac_mv = _kfac
        htilde_mv = _htilde
        with nogil:
            for i in range(xmax):
                v = piM13 * cbrt_mv[kmin + i]
                logv = logv_mv[kmin + i] * inv3 + logpiM13
                amp = ampc * kfac_mv[i]
                _spa_bin_kernel(
                    v, logv, amp,
                    pfaN, pfa2, pfa3, pfa4, pfa5, pfl5, pfa6_adj, pfl6, pfa7,
                    &re_val, &im_val,
                )
                htilde_mv[i].real = re_val
                htilde_mv[i].imag = im_val


@cython.wraparound(False)
@cython.boundscheck(False)
@cython.cdivision(True)
def spa_tmplt_inline_sequence(float piM, float pfaN,
                      float pfa2, float pfa3,
                      float pfa4, float pfa5,
                      float pfl5, float pfa6,
                      float pfl6, float pfa7,
                      float ampc,
                      numpy.ndarray[numpy.float32_t, ndim=1] _fvals,
                      numpy.ndarray[numpy.complex64_t, ndim=1] _htilde,
                      ):
    cdef Py_ssize_t xmax = _fvals.shape[0]
    if xmax <= 0:
        return
    if _htilde.shape[0] < xmax:
        raise ValueError("Output array _htilde is shorter than _fvals")

    cdef double piM13_d = cbrt(<double>piM)
    cdef float logpiM13 = <float>log(piM13_d)
    cdef float pfa6_adj = <float>(<double>pfa6 + <double>pfl6 * log(4.0))
    cdef float inv3 = <float>(1.0 / 3.0)
    cdef int nthreads = _get_num_threads()
    cdef Py_ssize_t i
    cdef double f13_d
    cdef float f, v, logv, amp, re_val, im_val

    cdef float* htilde_f
    cdef float* fvals

    cdef const float[:] fvals_mv
    cdef float complex[:] htilde_mv

    if _fvals.flags.c_contiguous and _htilde.flags.c_contiguous:
        htilde_f = <float*>&_htilde[0]
        fvals = &_fvals[0]

        if nthreads > 1 and xmax >= _OMP_SEQ_THRESHOLD:
            for i in prange(xmax, nogil=True, schedule="static", num_threads=nthreads):
                f = fvals[i]
                f13_d = cbrt(<double>f)
                v = <float>(piM13_d * f13_d)
                logv = logf(f) * inv3 + logpiM13
                amp = ampc / (f * sqrtf(<float>f13_d))
                _spa_bin_kernel(
                    v, logv, amp,
                    pfaN, pfa2, pfa3, pfa4, pfa5, pfl5, pfa6_adj, pfl6, pfa7,
                    &htilde_f[2 * i], &htilde_f[2 * i + 1],
                )
        else:
            with nogil:
                for i in range(xmax):
                    f = fvals[i]
                    f13_d = cbrt(<double>f)
                    v = <float>(piM13_d * f13_d)
                    logv = logf(f) * inv3 + logpiM13
                    amp = ampc / (f * sqrtf(<float>f13_d))
                    _spa_bin_kernel(
                        v, logv, amp,
                        pfaN, pfa2, pfa3, pfa4, pfa5, pfl5, pfa6_adj, pfl6, pfa7,
                        &htilde_f[2 * i], &htilde_f[2 * i + 1],
                    )
    else:
        fvals_mv = _fvals
        htilde_mv = _htilde
        with nogil:
            for i in range(xmax):
                f = fvals_mv[i]
                f13_d = cbrt(<double>f)
                v = <float>(piM13_d * f13_d)
                logv = logf(f) * inv3 + logpiM13
                amp = ampc / (f * sqrtf(<float>f13_d))
                _spa_bin_kernel(
                    v, logv, amp,
                    pfaN, pfa2, pfa3, pfa4, pfa5, pfl5, pfa6_adj, pfl6, pfa7,
                    &re_val, &im_val,
                )
                htilde_mv[i].real = re_val
                htilde_mv[i].imag = im_val


def spa_tmplt_engine(htilde,  kmin,  phase_order, delta_f, piM,  pfaN,
                    pfa2,  pfa3,  pfa4,  pfa5,  pfl5,
                    pfa6,  pfl6,  pfa7, amp_factor):
    """ Calculate the spa tmplt phase
    """
    if len(htilde) == 0:
        return
    kfac = spa_tmplt_precondition(len(htilde), delta_f, kmin).data
    cbrt_vec = get_cbrt(len(htilde)*delta_f + kmin, delta_f).data
    logv_vec = get_log(len(htilde)*delta_f + kmin, delta_f).data
    spa_tmplt_inline(piM, pfaN, pfa2, pfa3, pfa4, pfa5, pfl5,
                      pfa6, pfl6, pfa7, amp_factor,
                      kmin, logv_vec, cbrt_vec, kfac, htilde.data,
                      )
