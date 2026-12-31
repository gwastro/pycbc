# cython: language_level=3
import numpy
cimport numpy
from cython import boundscheck, cdivision, wraparound
from cython.parallel cimport prange
from libc.math cimport M_PI, cos, floor, sin
from libc.stdint cimport uint32_t
from libc.stdlib cimport free, malloc
from pycbc import scheme as _pycbc_scheme
from pycbc.types import real_same_precision_as

cdef extern from *:
    """
    #include <cmath>
    #include <complex>
    #include <cstddef>
    #include <cstdint>

    #ifdef _OPENMP
    static inline int _pycbc_omp_enabled(void) { return 1; }
    #else
    static inline int _pycbc_omp_enabled(void) { return 0; }
    #endif

    struct _PycbcFreqTask {
        int bin_idx;
        Py_ssize_t start;
        Py_ssize_t end;
    };

    static const int _PYCBC_CHUNK_SIZE = 256;
    static const int _PYCBC_SIMD_LANES = 8;
    static const int _PYCBC_TILE_TRIG_MAX = 32;
    static const Py_ssize_t _PYCBC_REANCHOR_F32 = 512;
    static const Py_ssize_t _PYCBC_REANCHOR_F64 = 4096;
    static const int _PYCBC_ANCHOR_RESET_BLOCKS = 32;

    template <typename RealT>
    static inline void _pycbc_eval_block_vec(
        const RealT * __restrict__ v1_ri,
        Py_ssize_t b_start,
        Py_ssize_t b_end,
        int tile_len,
        RealT * __restrict__ pr,
        RealT * __restrict__ pi,
        const RealT * __restrict__ vsr,
        const RealT * __restrict__ vsi,
        RealT * __restrict__ ar,
        RealT * __restrict__ ai
    ) {
        for (Py_ssize_t j = b_start; j < b_end; ++j) {
            const RealT vr = v1_ri[2 * j];
            const RealT vi = v1_ri[2 * j + 1];
            #ifdef _OPENMP
            #pragma omp simd
            #endif
            for (int t = 0; t < tile_len; ++t) {
                const RealT t1 = pr[t];
                const RealT t2 = pi[t];
                ar[t] += vr * t1 - vi * t2;
                ai[t] += vr * t2 + vi * t1;
                pr[t] = t1 * vsr[t] - t2 * vsi[t];
                pi[t] = t1 * vsi[t] + t2 * vsr[t];
            }
        }
    }

    template <typename RealT>
    static inline void _pycbc_accum_vec8_j(
        const RealT * __restrict__ vr_buf,
        const RealT * __restrict__ vi_buf,
        int vec_end,
        RealT * __restrict__ pr,
        RealT * __restrict__ pi,
        RealT step_r,
        RealT step_i,
        RealT * __restrict__ ar,
        RealT * __restrict__ ai
    ) {
        for (int m = 0; m < vec_end; m += 8) {
            #ifdef _OPENMP
            #pragma omp simd
            #endif
            for (int lane = 0; lane < 8; ++lane) {
                const RealT vr = vr_buf[m + lane];
                const RealT vi = vi_buf[m + lane];
                const RealT t1 = pr[lane];
                const RealT t2 = pi[lane];
                ar[lane] += vr * t1 - vi * t2;
                ai[lane] += vr * t2 + vi * t1;
                pr[lane] = t1 * step_r - t2 * step_i;
                pi[lane] = t1 * step_i + t2 * step_r;
            }
        }
    }

    template <typename RealT>
    static inline void _pycbc_accum_chunk_simd_j(
        const RealT * __restrict__ vr_buf,
        const RealT * __restrict__ vi_buf,
        int chunk_len,
        Py_ssize_t c_start,
        double base_freq,
        double p0r,
        double p0i,
        double dr,
        double di,
        RealT step_r,
        RealT step_i,
        double * __restrict__ out_r,
        double * __restrict__ out_i
    ) {
        RealT pr[_PYCBC_SIMD_LANES];
        RealT pi[_PYCBC_SIMD_LANES];
        RealT ar[_PYCBC_SIMD_LANES];
        RealT ai[_PYCBC_SIMD_LANES];
        double cur_r, cur_i, nxt_r, nxt_i;
        double sum_r = 0.0;
        double sum_i = 0.0;
        const int vec_end = chunk_len - (chunk_len % _PYCBC_SIMD_LANES);

        if (vec_end > 0) {
            cur_r = p0r;
            cur_i = p0i;
            for (int lane = 0; lane < _PYCBC_SIMD_LANES; ++lane) {
                pr[lane] = static_cast<RealT>(cur_r);
                pi[lane] = static_cast<RealT>(cur_i);
                ar[lane] = static_cast<RealT>(0.0);
                ai[lane] = static_cast<RealT>(0.0);
                nxt_r = cur_r * dr - cur_i * di;
                nxt_i = cur_r * di + cur_i * dr;
                cur_r = nxt_r;
                cur_i = nxt_i;
            }

            _pycbc_accum_vec8_j<RealT>(
                vr_buf, vi_buf, vec_end, pr, pi, step_r, step_i, ar, ai
            );

            for (int lane = 0; lane < _PYCBC_SIMD_LANES; ++lane) {
                sum_r += static_cast<double>(ar[lane]);
                sum_i += static_cast<double>(ai[lane]);
            }
        }

        if (vec_end < chunk_len) {
            if (vec_end == 0) {
                cur_r = p0r;
                cur_i = p0i;
            } else {
                const double cycles = base_freq * static_cast<double>(c_start + vec_end);
                const double angle = 2.0 * M_PI * (cycles - std::floor(cycles));
                cur_r = std::cos(angle);
                cur_i = std::sin(angle);
            }
            for (int m = vec_end; m < chunk_len; ++m) {
                const double vr = static_cast<double>(vr_buf[m]);
                const double vi = static_cast<double>(vi_buf[m]);
                sum_r += vr * cur_r - vi * cur_i;
                sum_i += vr * cur_i + vi * cur_r;
                nxt_r = cur_r * dr - cur_i * di;
                nxt_i = cur_r * di + cur_i * dr;
                cur_r = nxt_r;
                cur_i = nxt_i;
            }
        }

        out_r[0] += sum_r;
        out_i[0] += sum_i;
    }

    template <typename RealT, typename ComplexT>
    static inline void _pycbc_eval_range_small_n(
        const ComplexT * __restrict__ v1_ptr,
        Py_ssize_t r_start,
        Py_ssize_t r_end,
        int i_start,
        int count,
        const double * __restrict__ base_freq_ptr,
        const double * __restrict__ dr_ptr,
        const double * __restrict__ di_ptr,
        const double * __restrict__ chunk_dr_ptr,
        const double * __restrict__ chunk_di_ptr,
        const RealT * __restrict__ step_r_ptr,
        const RealT * __restrict__ step_i_ptr,
        double * __restrict__ acc_r,
        double * __restrict__ acc_i
    ) {
        RealT vr_buf[_PYCBC_CHUNK_SIZE];
        RealT vi_buf[_PYCBC_CHUNK_SIZE];
        double anchor_r[4];
        double anchor_i[4];

        for (int t = 0; t < count; ++t) {
            const double cycles = base_freq_ptr[i_start + t] * static_cast<double>(r_start);
            const double angle = 2.0 * M_PI * (cycles - std::floor(cycles));
            anchor_r[t] = std::cos(angle);
            anchor_i[t] = std::sin(angle);
        }

        Py_ssize_t c_start = r_start;
        int chunk_idx = 0;
        while (c_start < r_end) {
            int chunk_len = static_cast<int>(r_end - c_start);
            if (chunk_len > _PYCBC_CHUNK_SIZE) {
                chunk_len = _PYCBC_CHUNK_SIZE;
            }

            if (chunk_idx > 0 && (chunk_idx % _PYCBC_ANCHOR_RESET_BLOCKS) == 0) {
                for (int t = 0; t < count; ++t) {
                    const double cycles = base_freq_ptr[i_start + t] * static_cast<double>(c_start);
                    const double angle = 2.0 * M_PI * (cycles - std::floor(cycles));
                    anchor_r[t] = std::cos(angle);
                    anchor_i[t] = std::sin(angle);
                }
            }

            for (int m = 0; m < chunk_len; ++m) {
                vr_buf[m] = static_cast<RealT>(std::real(v1_ptr[c_start + m]));
                vi_buf[m] = static_cast<RealT>(std::imag(v1_ptr[c_start + m]));
            }

            for (int t = 0; t < count; ++t) {
                const int idx = i_start + t;
                _pycbc_accum_chunk_simd_j<RealT>(
                    vr_buf,
                    vi_buf,
                    chunk_len,
                    c_start,
                    base_freq_ptr[idx],
                    anchor_r[t],
                    anchor_i[t],
                    dr_ptr[idx],
                    di_ptr[idx],
                    step_r_ptr[idx],
                    step_i_ptr[idx],
                    &acc_r[t],
                    &acc_i[t]
                );
                if (chunk_len == _PYCBC_CHUNK_SIZE) {
                    const double ar = anchor_r[t];
                    const double ai = anchor_i[t];
                    const double cdr = chunk_dr_ptr[idx];
                    const double cdi = chunk_di_ptr[idx];
                    anchor_r[t] = ar * cdr - ai * cdi;
                    anchor_i[t] = ar * cdi + ai * cdr;
                }
            }

            c_start += chunk_len;
            ++chunk_idx;
        }
    }

    template <typename RealT, typename ComplexT>
    static inline void _pycbc_eval_range_vec_tile(
        const ComplexT * __restrict__ v1_ptr,
        Py_ssize_t r_start,
        Py_ssize_t r_end,
        int i_start,
        int tile_len,
        const double * __restrict__ base_freq_ptr,
        const double * __restrict__ blk_dr_ptr,
        const double * __restrict__ blk_di_ptr,
        const RealT * __restrict__ vsr_ptr,
        const RealT * __restrict__ vsi_ptr,
        double * __restrict__ acc_r,
        double * __restrict__ acc_i
    ) {
        RealT pr[_PYCBC_TILE_TRIG_MAX];
        RealT pi[_PYCBC_TILE_TRIG_MAX];
        RealT ar[_PYCBC_TILE_TRIG_MAX];
        RealT ai[_PYCBC_TILE_TRIG_MAX];
        double anchor_r[_PYCBC_TILE_TRIG_MAX];
        double anchor_i[_PYCBC_TILE_TRIG_MAX];

        const Py_ssize_t reanchor =
            (sizeof(RealT) == sizeof(float)) ? _PYCBC_REANCHOR_F32 : _PYCBC_REANCHOR_F64;
        const bool same_prec = (sizeof(ComplexT) == 2 * sizeof(RealT));
        const RealT *v1_ri = reinterpret_cast<const RealT *>(v1_ptr);
        const RealT *vsr_t = vsr_ptr + i_start;
        const RealT *vsi_t = vsi_ptr + i_start;

        for (int t = 0; t < tile_len; ++t) {
            const double cycles = base_freq_ptr[i_start + t] * static_cast<double>(r_start);
            const double angle = 2.0 * M_PI * (cycles - std::floor(cycles));
            anchor_r[t] = std::cos(angle);
            anchor_i[t] = std::sin(angle);
        }

        Py_ssize_t b_start = r_start;
        int blk_idx = 0;
        while (b_start < r_end) {
            Py_ssize_t b_end = b_start + reanchor;
            if (b_end > r_end) {
                b_end = r_end;
            }

            if (blk_idx > 0 && (blk_idx % _PYCBC_ANCHOR_RESET_BLOCKS) == 0) {
                for (int t = 0; t < tile_len; ++t) {
                    const double cycles = base_freq_ptr[i_start + t] * static_cast<double>(b_start);
                    const double angle = 2.0 * M_PI * (cycles - std::floor(cycles));
                    anchor_r[t] = std::cos(angle);
                    anchor_i[t] = std::sin(angle);
                }
            }

            for (int t = 0; t < tile_len; ++t) {
                pr[t] = static_cast<RealT>(anchor_r[t]);
                pi[t] = static_cast<RealT>(anchor_i[t]);
                ar[t] = static_cast<RealT>(0.0);
                ai[t] = static_cast<RealT>(0.0);
            }

            if (same_prec) {
                _pycbc_eval_block_vec<RealT>(
                    v1_ri, b_start, b_end, tile_len, pr, pi, vsr_t, vsi_t, ar, ai
                );
            } else {
                for (Py_ssize_t j = b_start; j < b_end; ++j) {
                    const RealT vr = static_cast<RealT>(std::real(v1_ptr[j]));
                    const RealT vi = static_cast<RealT>(std::imag(v1_ptr[j]));
                    for (int t = 0; t < tile_len; ++t) {
                        const RealT t1 = pr[t];
                        const RealT t2 = pi[t];
                        ar[t] += vr * t1 - vi * t2;
                        ai[t] += vr * t2 + vi * t1;
                        pr[t] = t1 * vsr_t[t] - t2 * vsi_t[t];
                        pi[t] = t1 * vsi_t[t] + t2 * vsr_t[t];
                    }
                }
            }

            for (int t = 0; t < tile_len; ++t) {
                acc_r[t] += static_cast<double>(ar[t]);
                acc_i[t] += static_cast<double>(ai[t]);
            }

            if (b_end < r_end) {
                for (int t = 0; t < tile_len; ++t) {
                    const int idx = i_start + t;
                    const double cur_r = anchor_r[t];
                    const double cur_i = anchor_i[t];
                    const double bdr = blk_dr_ptr[idx];
                    const double bdi = blk_di_ptr[idx];
                    anchor_r[t] = cur_r * bdr - cur_i * bdi;
                    anchor_i[t] = cur_r * bdi + cur_i * bdr;
                }
            }

            b_start = b_end;
            ++blk_idx;
        }
    }

    template <typename RealT, typename ComplexT>
    static inline void _pycbc_eval_range_triggers(
        const ComplexT * __restrict__ v1_ptr,
        Py_ssize_t r_start,
        Py_ssize_t r_end,
        int i_start,
        int i_end,
        const double * __restrict__ base_freq_ptr,
        const double * __restrict__ dr_ptr,
        const double * __restrict__ di_ptr,
        const double * __restrict__ chunk_dr_ptr,
        const double * __restrict__ chunk_di_ptr,
        const double * __restrict__ blk_dr_ptr,
        const double * __restrict__ blk_di_ptr,
        const RealT * __restrict__ vsr_ptr,
        const RealT * __restrict__ vsi_ptr,
        const RealT * __restrict__ step_r_ptr,
        const RealT * __restrict__ step_i_ptr,
        double * __restrict__ out_r,
        double * __restrict__ out_i
    ) {
        int cur = i_start;
        int off = 0;
        while (cur < i_end) {
            const int rem = i_end - cur;
            if (rem >= 4) {
                const int chunk = (rem > _PYCBC_TILE_TRIG_MAX) ? _PYCBC_TILE_TRIG_MAX : rem;
                _pycbc_eval_range_vec_tile<RealT, ComplexT>(
                    v1_ptr,
                    r_start,
                    r_end,
                    cur,
                    chunk,
                    base_freq_ptr,
                    blk_dr_ptr,
                    blk_di_ptr,
                    vsr_ptr,
                    vsi_ptr,
                    out_r + off,
                    out_i + off
                );
                cur += chunk;
                off += chunk;
            } else {
                _pycbc_eval_range_small_n<RealT, ComplexT>(
                    v1_ptr,
                    r_start,
                    r_end,
                    cur,
                    rem,
                    base_freq_ptr,
                    dr_ptr,
                    di_ptr,
                    chunk_dr_ptr,
                    chunk_di_ptr,
                    step_r_ptr,
                    step_i_ptr,
                    out_r + off,
                    out_i + off
                );
                cur += rem;
                off += rem;
            }
        }
    }

    template <typename RealT, typename ComplexT>
    static inline void _pycbc_eval_trigger_tile_all_bins(
        RealT * __restrict__ chisq_ptr,
        const ComplexT * __restrict__ v1_ptr,
        const uint32_t * __restrict__ bins_ptr,
        const RealT * __restrict__ weights_ptr,
        int nbins,
        int i_start,
        int i_end,
        const double * __restrict__ base_freq_ptr,
        const double * __restrict__ dr_ptr,
        const double * __restrict__ di_ptr,
        const double * __restrict__ chunk_dr_ptr,
        const double * __restrict__ chunk_di_ptr,
        const double * __restrict__ blk_dr_ptr,
        const double * __restrict__ blk_di_ptr,
        const RealT * __restrict__ vsr_ptr,
        const RealT * __restrict__ vsi_ptr,
        const RealT * __restrict__ step_r_ptr,
        const RealT * __restrict__ step_i_ptr
    ) {
        double acc_r[_PYCBC_TILE_TRIG_MAX];
        double acc_i[_PYCBC_TILE_TRIG_MAX];
        const int tile_len = i_end - i_start;

        for (int r = 0; r < nbins; ++r) {
            const Py_ssize_t bstart = bins_ptr[r];
            const Py_ssize_t bend = bins_ptr[r + 1];
            if (bend <= bstart) {
                continue;
            }
            for (int t = 0; t < tile_len; ++t) {
                acc_r[t] = 0.0;
                acc_i[t] = 0.0;
            }
            _pycbc_eval_range_triggers<RealT, ComplexT>(
                v1_ptr,
                bstart,
                bend,
                i_start,
                i_end,
                base_freq_ptr,
                dr_ptr,
                di_ptr,
                chunk_dr_ptr,
                chunk_di_ptr,
                blk_dr_ptr,
                blk_di_ptr,
                vsr_ptr,
                vsi_ptr,
                step_r_ptr,
                step_i_ptr,
                acc_r,
                acc_i
            );
            const RealT w = weights_ptr[r];
            for (int t = 0; t < tile_len; ++t) {
                chisq_ptr[i_start + t] +=
                    w * static_cast<RealT>(acc_r[t] * acc_r[t] + acc_i[t] * acc_i[t]);
            }
        }
    }
    """
    int _pycbc_omp_enabled() nogil

    struct _PycbcFreqTask:
        int bin_idx
        Py_ssize_t start
        Py_ssize_t end

    void _pycbc_eval_range_triggers[RealT, ComplexT](
        const ComplexT *v1_ptr,
        Py_ssize_t r_start,
        Py_ssize_t r_end,
        int i_start,
        int i_end,
        const double *base_freq_ptr,
        const double *dr_ptr,
        const double *di_ptr,
        const double *chunk_dr_ptr,
        const double *chunk_di_ptr,
        const double *blk_dr_ptr,
        const double *blk_di_ptr,
        const RealT *vsr_ptr,
        const RealT *vsi_ptr,
        const RealT *step_r_ptr,
        const RealT *step_i_ptr,
        double *out_r,
        double *out_i,
    ) nogil

    void _pycbc_eval_trigger_tile_all_bins[RealT, ComplexT](
        RealT *chisq_ptr,
        const ComplexT *v1_ptr,
        const uint32_t *bins_ptr,
        const RealT *weights_ptr,
        int nbins,
        int i_start,
        int i_end,
        const double *base_freq_ptr,
        const double *dr_ptr,
        const double *di_ptr,
        const double *chunk_dr_ptr,
        const double *chunk_di_ptr,
        const double *blk_dr_ptr,
        const double *blk_di_ptr,
        const RealT *vsr_ptr,
        const RealT *vsi_ptr,
        const RealT *step_r_ptr,
        const RealT *step_i_ptr,
    ) nogil

ctypedef fused REALTYPE:
    float
    double

ctypedef fused COMPLEXTYPE:
    float complex
    double complex

cdef enum:
    CHUNK_SIZE = 256
    SIMD_LANES = 8
    TILE_TRIG_MAX = 32
    REANCHOR_F32 = 512
    REANCHOR_F64 = 4096
    STACK_TRIG_MAX = 256
    TASK_SAMPLES = 4096
    PARALLEL_WORK_THRESHOLD = 32768
    ACCUM_PARALLEL_THRESHOLD = 131072


cdef inline int _get_scheme_num_threads():
    cdef int nthreads
    if not _pycbc_omp_enabled():
        return 1
    nthreads = int(getattr(_pycbc_scheme.mgr.state, "num_threads", 1))
    if nthreads < 1:
        return 1
    return nthreads


@boundscheck(False)
@wraparound(False)
def chisq_accum_bin_cython(
    numpy.ndarray[REALTYPE, ndim=1] chisq,
    numpy.ndarray[COMPLEXTYPE, ndim=1] q,
    int N,
):
    cdef Py_ssize_t i
    cdef Py_ssize_t n_elem = N
    cdef REALTYPE *chisq_ptr
    cdef COMPLEXTYPE *q_ptr
    cdef REALTYPE qr, qi
    cdef REALTYPE[:] chisq_mv
    cdef COMPLEXTYPE[:] q_mv
    cdef int max_threads

    if n_elem <= 0:
        return
    if n_elem > chisq.shape[0] or n_elem > q.shape[0]:
        raise ValueError("N exceeds input array length in chisq_accum_bin_cython")

    if chisq.flags.c_contiguous and q.flags.c_contiguous:
        chisq_ptr = &chisq[0]
        q_ptr = &q[0]
        max_threads = _get_scheme_num_threads()
        if max_threads > 1 and n_elem >= ACCUM_PARALLEL_THRESHOLD:
            for i in prange(n_elem, nogil=True, schedule="static", num_threads=max_threads):
                qr = q_ptr[i].real
                qi = q_ptr[i].imag
                chisq_ptr[i] += qr * qr + qi * qi
        else:
            with nogil:
                for i in range(n_elem):
                    qr = q_ptr[i].real
                    qi = q_ptr[i].imag
                    chisq_ptr[i] += qr * qr + qi * qi
    else:
        chisq_mv = chisq
        q_mv = q
        with nogil:
            for i in range(n_elem):
                qr = q_mv[i].real
                qi = q_mv[i].imag
                chisq_mv[i] += qr * qr + qi * qi


@boundscheck(False)
@wraparound(False)
@cdivision(True)
def point_chisq_code(
    numpy.ndarray[REALTYPE, ndim=1] chisq,
    numpy.ndarray[COMPLEXTYPE, ndim=1] v1,
    int n,
    int slen,
    numpy.ndarray[REALTYPE, ndim=1] shifts,
    numpy.ndarray[numpy.uint32_t, ndim=1] bins,
    int blen,
    numpy.ndarray[REALTYPE, ndim=1] weights,
):
    cdef int nbins = blen
    cdef int i, r, max_threads, tile_idx, i_start, i_end, tile_end
    cdef Py_ssize_t total_samples = 0
    cdef Py_ssize_t bstart, bend, pos, t_end, v1_len, idx_flat
    cdef Py_ssize_t reanchor_len
    cdef int num_tasks, task_idx
    cdef double inv_slen, freq, dtheta, step_theta, chunk_theta, blk_theta, tr, ti
    cdef REALTYPE w

    # Stack buffers for common case n <= 256 (zero heap allocations)
    cdef double base_freq_stack[STACK_TRIG_MAX]
    cdef double dr_stack[STACK_TRIG_MAX]
    cdef double di_stack[STACK_TRIG_MAX]
    cdef double chunk_dr_stack[STACK_TRIG_MAX]
    cdef double chunk_di_stack[STACK_TRIG_MAX]
    cdef double blk_dr_stack[STACK_TRIG_MAX]
    cdef double blk_di_stack[STACK_TRIG_MAX]
    cdef REALTYPE vsr_stack[STACK_TRIG_MAX]
    cdef REALTYPE vsi_stack[STACK_TRIG_MAX]
    cdef REALTYPE step_r_stack[STACK_TRIG_MAX]
    cdef REALTYPE step_i_stack[STACK_TRIG_MAX]

    cdef double *base_freq_ptr = base_freq_stack
    cdef double *dr_ptr = dr_stack
    cdef double *di_ptr = di_stack
    cdef double *chunk_dr_ptr = chunk_dr_stack
    cdef double *chunk_di_ptr = chunk_di_stack
    cdef double *blk_dr_ptr = blk_dr_stack
    cdef double *blk_di_ptr = blk_di_stack
    cdef REALTYPE *vsr_ptr = vsr_stack
    cdef REALTYPE *vsi_ptr = vsi_stack
    cdef REALTYPE *step_r_ptr = step_r_stack
    cdef REALTYPE *step_i_ptr = step_i_stack
    cdef void *heap_trig_buf = NULL

    # Task buffers for frequency-chunk parallelism (when n < 8 * max_threads)
    cdef _PycbcFreqTask *tasks = NULL
    cdef double *partials = NULL
    cdef double *partial_r = NULL
    cdef double *partial_i = NULL
    cdef double *bin_r = NULL
    cdef double *bin_i = NULL
    cdef Py_ssize_t task_doubles, bin_doubles

    if n <= 0 or nbins <= 0 or slen <= 0:
        return

    if (
        chisq.shape[0] < n
        or shifts.shape[0] < n
        or bins.shape[0] < nbins + 1
        or weights.shape[0] < nbins
        or v1.shape[0] == 0
    ):
        raise ValueError("Input array too short in point_chisq_code")

    cdef bint chisq_copied = not chisq.flags.c_contiguous
    cdef numpy.ndarray[REALTYPE, ndim=1] chisq_c = (
        numpy.ascontiguousarray(chisq) if chisq_copied else chisq
    )
    cdef numpy.ndarray[COMPLEXTYPE, ndim=1] v1_c = (
        v1 if v1.flags.c_contiguous else numpy.ascontiguousarray(v1)
    )
    cdef numpy.ndarray[REALTYPE, ndim=1] shifts_c = (
        shifts if shifts.flags.c_contiguous else numpy.ascontiguousarray(shifts)
    )
    cdef numpy.ndarray[numpy.uint32_t, ndim=1] bins_c = (
        bins if bins.flags.c_contiguous else numpy.ascontiguousarray(bins)
    )
    cdef numpy.ndarray[REALTYPE, ndim=1] weights_c = (
        weights if weights.flags.c_contiguous else numpy.ascontiguousarray(weights)
    )

    cdef REALTYPE *chisq_ptr = &chisq_c[0]
    cdef const COMPLEXTYPE *v1_ptr = &v1_c[0]
    cdef const REALTYPE *shifts_ptr = &shifts_c[0]
    cdef const uint32_t *bins_ptr = &bins_c[0]
    cdef const REALTYPE *weights_ptr = &weights_c[0]

    v1_len = v1_c.shape[0]
    for r in range(nbins):
        if bins_ptr[r] > <uint32_t>v1_len or bins_ptr[r + 1] > <uint32_t>v1_len:
            raise ValueError("Bin edge exceeds v1 length in point_chisq_code")
        if bins_ptr[r + 1] > bins_ptr[r]:
            total_samples += bins_ptr[r + 1] - bins_ptr[r]
    if total_samples == 0:
        return

    max_threads = _get_scheme_num_threads()
    reanchor_len = REANCHOR_F32 if REALTYPE is float else REANCHOR_F64

    if n > STACK_TRIG_MAX:
        heap_trig_buf = malloc(
            (<size_t>n) * (7 * sizeof(double) + 4 * sizeof(REALTYPE))
        )
        if heap_trig_buf == NULL:
            raise MemoryError("Failed to allocate scratch memory in point_chisq_code")
        base_freq_ptr = <double *>heap_trig_buf
        dr_ptr = base_freq_ptr + n
        di_ptr = dr_ptr + n
        chunk_dr_ptr = di_ptr + n
        chunk_di_ptr = chunk_dr_ptr + n
        blk_dr_ptr = chunk_di_ptr + n
        blk_di_ptr = blk_dr_ptr + n
        vsr_ptr = <REALTYPE *>(blk_di_ptr + n)
        vsi_ptr = vsr_ptr + n
        step_r_ptr = vsi_ptr + n
        step_i_ptr = step_r_ptr + n

    try:
        with nogil:
            inv_slen = 1.0 / (<double>slen)
            for i in range(n):
                freq = (<double>shifts_ptr[i]) * inv_slen
                base_freq_ptr[i] = freq
                dtheta = 2.0 * M_PI * (freq - floor(freq))
                dr_ptr[i] = cos(dtheta)
                di_ptr[i] = sin(dtheta)
                chunk_theta = (<double>CHUNK_SIZE) * dtheta
                chunk_dr_ptr[i] = cos(chunk_theta)
                chunk_di_ptr[i] = sin(chunk_theta)
                blk_theta = (<double>reanchor_len) * dtheta
                blk_dr_ptr[i] = cos(blk_theta)
                blk_di_ptr[i] = sin(blk_theta)
                vsr_ptr[i] = <REALTYPE>dr_ptr[i]
                vsi_ptr[i] = <REALTYPE>di_ptr[i]
                step_theta = (<double>SIMD_LANES) * dtheta
                step_r_ptr[i] = <REALTYPE>cos(step_theta)
                step_i_ptr[i] = <REALTYPE>sin(step_theta)

            if max_threads <= 1 or total_samples * (<Py_ssize_t>n) < PARALLEL_WORK_THRESHOLD:
                # Serial fast path: zero OpenMP overhead
                i_start = 0
                while i_start < n:
                    i_end = i_start + TILE_TRIG_MAX
                    if i_end > n:
                        i_end = n
                    _pycbc_eval_trigger_tile_all_bins(
                        chisq_ptr,
                        v1_ptr,
                        bins_ptr,
                        weights_ptr,
                        nbins,
                        i_start,
                        i_end,
                        base_freq_ptr,
                        dr_ptr,
                        di_ptr,
                        chunk_dr_ptr,
                        chunk_di_ptr,
                        blk_dr_ptr,
                        blk_di_ptr,
                        vsr_ptr,
                        vsi_ptr,
                        step_r_ptr,
                        step_i_ptr,
                    )
                    i_start = i_end

            elif n >= 8 * max_threads:
                # Trigger-parallel path: even partition across threads, zero reductions, bitwise deterministic
                for tile_idx in prange(max_threads, schedule="static", num_threads=max_threads):
                    i_start = <int>(((<Py_ssize_t>tile_idx) * (<Py_ssize_t>n)) // max_threads)
                    i_end = <int>(((<Py_ssize_t>(tile_idx + 1)) * (<Py_ssize_t>n)) // max_threads)
                    while i_start < i_end:
                        tile_end = i_start + TILE_TRIG_MAX
                        if tile_end > i_end:
                            tile_end = i_end
                        _pycbc_eval_trigger_tile_all_bins(
                            chisq_ptr,
                            v1_ptr,
                            bins_ptr,
                            weights_ptr,
                            nbins,
                            i_start,
                            tile_end,
                            base_freq_ptr,
                            dr_ptr,
                            di_ptr,
                            chunk_dr_ptr,
                            chunk_di_ptr,
                            blk_dr_ptr,
                            blk_di_ptr,
                            vsr_ptr,
                            vsi_ptr,
                            step_r_ptr,
                            step_i_ptr,
                        )
                        i_start = tile_end

            else:
                # Frequency-chunk-parallel path for small/medium n (< 8 * max_threads)
                num_tasks = 0
                for r in range(nbins):
                    bstart = bins_ptr[r]
                    bend = bins_ptr[r + 1]
                    if bend > bstart:
                        num_tasks += <int>((bend - bstart + TASK_SAMPLES - 1) // TASK_SAMPLES)

                task_doubles = (<Py_ssize_t>num_tasks) * (<Py_ssize_t>n)
                bin_doubles = (<Py_ssize_t>nbins) * (<Py_ssize_t>n)
                tasks = <_PycbcFreqTask *>malloc((<size_t>num_tasks) * sizeof(_PycbcFreqTask))
                partials = <double *>malloc(
                    2 * (<size_t>(task_doubles + bin_doubles)) * sizeof(double)
                )

                if tasks == NULL or partials == NULL:
                    i_start = 0
                    while i_start < n:
                        i_end = i_start + TILE_TRIG_MAX
                        if i_end > n:
                            i_end = n
                        _pycbc_eval_trigger_tile_all_bins(
                            chisq_ptr,
                            v1_ptr,
                            bins_ptr,
                            weights_ptr,
                            nbins,
                            i_start,
                            i_end,
                            base_freq_ptr,
                            dr_ptr,
                            di_ptr,
                            chunk_dr_ptr,
                            chunk_di_ptr,
                            blk_dr_ptr,
                            blk_di_ptr,
                            vsr_ptr,
                            vsi_ptr,
                            step_r_ptr,
                            step_i_ptr,
                        )
                        i_start = i_end
                else:
                    partial_r = partials
                    partial_i = partial_r + task_doubles
                    bin_r = partial_i + task_doubles
                    bin_i = bin_r + bin_doubles

                    task_idx = 0
                    for r in range(nbins):
                        bstart = bins_ptr[r]
                        bend = bins_ptr[r + 1]
                        pos = bstart
                        while pos < bend:
                            t_end = pos + TASK_SAMPLES
                            if t_end > bend:
                                t_end = bend
                            tasks[task_idx].bin_idx = r
                            tasks[task_idx].start = pos
                            tasks[task_idx].end = t_end
                            task_idx += 1
                            pos = t_end

                    for task_idx in prange(num_tasks, schedule="static", num_threads=max_threads):
                        for i in range(n):
                            partial_r[(<Py_ssize_t>task_idx) * (<Py_ssize_t>n) + i] = 0.0
                            partial_i[(<Py_ssize_t>task_idx) * (<Py_ssize_t>n) + i] = 0.0
                        _pycbc_eval_range_triggers(
                            v1_ptr,
                            tasks[task_idx].start,
                            tasks[task_idx].end,
                            0,
                            n,
                            base_freq_ptr,
                            dr_ptr,
                            di_ptr,
                            chunk_dr_ptr,
                            chunk_di_ptr,
                            blk_dr_ptr,
                            blk_di_ptr,
                            vsr_ptr,
                            vsi_ptr,
                            step_r_ptr,
                            step_i_ptr,
                            partial_r + (<Py_ssize_t>task_idx) * (<Py_ssize_t>n),
                            partial_i + (<Py_ssize_t>task_idx) * (<Py_ssize_t>n),
                        )

                    # Deterministic serial reduction across tasks in index order
                    for idx_flat in range(bin_doubles):
                        bin_r[idx_flat] = 0.0
                        bin_i[idx_flat] = 0.0

                    for task_idx in range(num_tasks):
                        r = tasks[task_idx].bin_idx
                        for i in range(n):
                            bin_r[(<Py_ssize_t>r) * (<Py_ssize_t>n) + i] += (
                                partial_r[(<Py_ssize_t>task_idx) * (<Py_ssize_t>n) + i]
                            )
                            bin_i[(<Py_ssize_t>r) * (<Py_ssize_t>n) + i] += (
                                partial_i[(<Py_ssize_t>task_idx) * (<Py_ssize_t>n) + i]
                            )

                    for r in range(nbins):
                        w = weights_ptr[r]
                        for i in range(n):
                            tr = bin_r[(<Py_ssize_t>r) * (<Py_ssize_t>n) + i]
                            ti = bin_i[(<Py_ssize_t>r) * (<Py_ssize_t>n) + i]
                            chisq_ptr[i] += w * (<REALTYPE>(tr * tr + ti * ti))
    finally:
        if heap_trig_buf != NULL:
            free(heap_trig_buf)
        if tasks != NULL:
            free(tasks)
        if partials != NULL:
            free(partials)

    if chisq_copied:
        chisq[:] = chisq_c


def chisq_accum_bin_numpy(chisq, q):
    chisq += q.squared_norm()


def chisq_accum_bin(chisq, q):
    chisq = numpy.array(chisq.data, copy=False)
    q = numpy.array(q.data, copy=False)
    N = len(chisq)
    chisq_accum_bin_cython(chisq, q, N)


def shift_sum(v1, shifts, bins, weights=None):
    real_type = real_same_precision_as(v1)
    shifts = numpy.array(shifts, dtype=real_type)

    bins = numpy.array(bins, dtype=numpy.uint32)
    blen = len(bins) - 1
    if weights is None:
        weights = numpy.ones(blen, dtype=real_type)
    weights = numpy.array(weights, dtype=real_type)
    v1 = numpy.array(v1.data, copy=False)
    slen = len(v1)
    n = int(len(shifts))

    # Create some output memory
    chisq = numpy.zeros(n, dtype=real_type)

    point_chisq_code(chisq, v1, n, slen, shifts, bins, blen, weights)

    return chisq
