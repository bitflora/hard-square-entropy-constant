// Multiprecision GEMM on the GPU for the hard-square CTMRG.
//
// Elements use the Rust #[repr(C)] layout of MpF<L>: u64 m[L] (little-endian
// mantissa, top bit set, value in [1/2,1)), i32 exp, u8 neg, 3 bytes pad.
// Seen as 32-bit words: W = 2L mantissa words, word W = exp, word W+1 = neg.
//
// C[i][j] = sum_t A[i][t] * B(t, j)   with B(t, j) = B[j][t] ("nt") or B[t][j] ("nn").
//
// Each thread owns one C element and a two's-complement fixed-point
// accumulator of 2L+4 words whose unit is 2^(emax - 32(2L+2)), exactly the
// MpAcc<L> convention on the host (L+2 limbs, unit 2^(emax - 64(L+1))).
// Products keep the same partial products as the CPU short product (columns
// >= W-4), are aligned to emax with a branch-free barrel shifter and added
// with one carry chain. The raw accumulator, emax and a 'started' flag are
// written out; the host normalises them (MpAcc::result).

#include <cuda_runtime.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#define TM 16
#define TN 16
#define KT 4

template <int N>
__device__ __forceinline__ void shr_words_bits(uint32_t (&x)[N], int q, int r, uint32_t fill) {
    // x >>= (32 q + r) with 'fill' shifted in at the top; requires q < N
#pragma unroll
    for (int bb = 16; bb >= 1; bb >>= 1) {
        if (bb < N) {
            bool on = (q & bb) != 0;
#pragma unroll
            for (int t = 0; t < N; t++) {
                uint32_t v = (t + bb < N) ? x[t + bb] : fill;
                x[t] = on ? v : x[t];
            }
        }
    }
#pragma unroll
    for (int t = 0; t < N; t++) {
        uint32_t hi = (t + 1 < N) ? x[t + 1] : fill;
        x[t] = __funnelshift_r(x[t], hi, r);
    }
}

template <int N>
__device__ __forceinline__ void shl_words_bits(uint32_t (&x)[N], int q, int r) {
    // x <<= (32 q + r); requires q < N
#pragma unroll
    for (int bb = 16; bb >= 1; bb >>= 1) {
        if (bb < N) {
            bool on = (q & bb) != 0;
#pragma unroll
            for (int t = N - 1; t >= 0; t--) {
                uint32_t v = (t - bb >= 0) ? x[t - bb] : 0u;
                x[t] = on ? v : x[t];
            }
        }
    }
#pragma unroll
    for (int t = N - 1; t >= 0; t--) {
        uint32_t lo = (t >= 1) ? x[t - 1] : 0u;
        x[t] = __funnelshift_l(lo, x[t], r);
    }
}

#define ZERO_EXP (-536870912)  // i32::MIN / 4, as MpF::zero()

template <int L>
struct Acc {
    static constexpr int W = 2 * L;
    static constexpr int PW = W + 2;
    static constexpr int AW = W + 4;
    uint32_t a[AW];
    long long emax;
    int started;

    __device__ __forceinline__ void init() {
#pragma unroll
        for (int t = 0; t < AW; t++) a[t] = 0;
        emax = 0;
        started = 0;
    }

    __device__ __forceinline__ void sar(long long d) {
        uint32_t fill = ((int32_t)a[AW - 1] < 0) ? 0xffffffffu : 0u;
        if (d >= 32LL * AW) {
#pragma unroll
            for (int t = 0; t < AW; t++) a[t] = fill;
            return;
        }
        shr_words_bits<AW>(a, (int)(d >> 5), (int)(d & 31), fill);
    }

    // acc += (-1)^neg * P * 2^(e - 32 PW), P = p[0..PW)
    __device__ __forceinline__ void add_raw(uint32_t (&p)[PW], long long e, bool neg) {
        if (!started) {
            started = 1;
            emax = e;
        } else if (e > emax) {
            sar(e - emax);
            emax = e;
        }
        long long s = emax - e;
        if (s >= 32LL * PW) return;
        shr_words_bits<PW>(p, (int)(s >> 5), (int)(s & 31), 0u);
        uint32_t mask = neg ? 0xffffffffu : 0u;
        uint32_t carry = neg ? 1u : 0u;
#pragma unroll
        for (int t = 0; t < AW; t++) {
            uint32_t v = ((t < PW) ? p[t] : 0u) ^ mask;
            uint64_t sum = (uint64_t)a[t] + v + carry;
            a[t] = (uint32_t)sum;
            carry = (uint32_t)(sum >> 32);
        }
    }

    // acc += x * y, x and y in element layout (pointers to 2L+2 words)
    __device__ __forceinline__ void add_prod(const uint32_t* x, const uint32_t* y) {
        if (x[W - 1] == 0 || y[W - 1] == 0) return;
        long long e = (long long)(int32_t)x[W] + (long long)(int32_t)y[W];
        bool neg = ((x[W + 1] ^ y[W + 1]) & 0xff) != 0;
        uint32_t prod[2 * W];
#pragma unroll
        for (int t = 0; t < 2 * W; t++) prod[t] = 0;
#pragma unroll
        for (int i = 0; i < W; i++) {
            uint32_t xi = x[i];
            uint64_t carry = 0;
#pragma unroll
            for (int j = 0; j < W; j++) {
                if (i + j >= W - 4) {
                    uint64_t t = (uint64_t)xi * y[j] + prod[i + j] + carry;
                    prod[i + j] = (uint32_t)t;
                    carry = t >> 32;
                }
            }
            prod[i + W] = (uint32_t)carry;
        }
        uint32_t p[PW];
#pragma unroll
        for (int t = 0; t < PW; t++) p[t] = prod[W - 2 + t];
        add_raw(p, e, neg);
    }

    // acc += x (element layout)
    __device__ __forceinline__ void add_elem(const uint32_t* x) {
        if (x[W - 1] == 0) return;
        uint32_t p[PW];
        p[0] = 0;
        p[1] = 0;
#pragma unroll
        for (int t = 0; t < W; t++) p[t + 2] = x[t];
        add_raw(p, (long long)(int32_t)x[W], (x[W + 1] & 0xff) != 0);
    }

    // normalise (truncating, as MpAcc::result) into element layout
    __device__ __forceinline__ void result_to(uint32_t* out) {
        uint32_t m[AW];
#pragma unroll
        for (int t = 0; t < AW; t++) m[t] = a[t];
        bool neg = (int32_t)m[AW - 1] < 0;
        if (neg) {
            uint32_t c = 1;
#pragma unroll
            for (int t = 0; t < AW; t++) {
                uint64_t v = (uint64_t)(~m[t]) + c;
                m[t] = (uint32_t)v;
                c = (uint32_t)(v >> 32);
            }
        }
        int top = -1;
        uint32_t tv = 0;
#pragma unroll
        for (int t = 0; t < AW; t++) {
            if (m[t] != 0) {
                top = t;
                tv = m[t];
            }
        }
        if (!started || top < 0) {
#pragma unroll
            for (int t = 0; t < W; t++) out[t] = 0;
            out[W] = (uint32_t)ZERO_EXP;
            out[W + 1] = 0;
            return;
        }
        int msb = 32 * top + 31 - __clz(tv);
        int shift = msb - (32 * W - 1);
        if (shift >= 0)
            shr_words_bits<AW>(m, shift >> 5, shift & 31, 0u);
        else
            shl_words_bits<AW>(m, (-shift) >> 5, (-shift) & 31);
#pragma unroll
        for (int t = 0; t < W; t++) out[t] = m[t];
        out[W] = (uint32_t)(int32_t)(shift + emax - 64);
        out[W + 1] = neg ? 1u : 0u;
    }

    // record: (L+2) u64 accumulator limbs, i64 emax, i64 started
    __device__ __forceinline__ void store(uint64_t* rec) {
#pragma unroll
        for (int t = 0; t < L + 2; t++) rec[t] = (uint64_t)a[2 * t] | ((uint64_t)a[2 * t + 1] << 32);
        rec[L + 2] = (uint64_t)emax;
        rec[L + 3] = (uint64_t)started;
    }
};

template <int L, bool BNN>
__global__ void __launch_bounds__(256) k_gemm(int m, int n, int k, const uint32_t* __restrict__ A, long long lda,
                                              const uint32_t* __restrict__ B, long long ldb, int lower,
                                              uint64_t* __restrict__ out, long long ldo) {
    constexpr int EW = 2 * L + 2;
    __shared__ uint32_t sa[TM][KT][EW];
    __shared__ uint32_t sb[TN][KT][EW];
    const int tx = threadIdx.x % TN, ty = threadIdx.x / TN;
    const int i0 = blockIdx.y * TM, j0 = blockIdx.x * TN;
    if (lower && j0 > i0 + TM - 1) return;
    const int i = i0 + ty, j = j0 + tx;
    const bool active = i < m && j < n && (!lower || j <= i);
    Acc<L> acc;
    acc.init();
    for (int k0 = 0; k0 < k; k0 += KT) {
        for (int idx = threadIdx.x; idx < TM * KT * EW; idx += 256) {
            int r = idx / (KT * EW), rem = idx % (KT * EW), kk = rem / EW, w = rem % EW;
            int gi = i0 + r, gk = k0 + kk;
            sa[r][kk][w] = (gi < m && gk < k) ? A[((long long)gi * lda + gk) * EW + w] : 0u;
        }
        if (!BNN) {
            for (int idx = threadIdx.x; idx < TN * KT * EW; idx += 256) {
                int r = idx / (KT * EW), rem = idx % (KT * EW), kk = rem / EW, w = rem % EW;
                int gj = j0 + r, gk = k0 + kk;
                sb[r][kk][w] = (gj < n && gk < k) ? B[((long long)gj * ldb + gk) * EW + w] : 0u;
            }
        } else {
            // B[t][j]: consecutive j are contiguous
            for (int idx = threadIdx.x; idx < TN * KT * EW; idx += 256) {
                int kk = idx / (TN * EW), rem = idx % (TN * EW), r = rem / EW, w = rem % EW;
                int gj = j0 + r, gk = k0 + kk;
                sb[r][kk][w] = (gj < n && gk < k) ? B[((long long)gk * ldb + gj) * EW + w] : 0u;
            }
        }
        __syncthreads();
        if (active) {
#pragma unroll 1
            for (int kk = 0; kk < KT; kk++) acc.add_prod(&sa[ty][kk][0], &sb[tx][kk][0]);
        }
        __syncthreads();
    }
    if (active) acc.store(out + ((long long)i * ldo + j) * (L + 4));
}

static void* g_buf[3] = {0, 0, 0};
static size_t g_cap[3] = {0, 0, 0};

static int ensure(int s, size_t bytes) {
    if (g_cap[s] >= bytes) return 0;
    if (g_buf[s]) cudaFree(g_buf[s]);
    g_buf[s] = 0;
    g_cap[s] = 0;
    if (cudaMalloc(&g_buf[s], bytes) != cudaSuccess) return -1;
    g_cap[s] = bytes;
    return 0;
}

#define CK(x)                                                                                       \
    do {                                                                                            \
        cudaError_t e_ = (x);                                                                       \
        if (e_ != cudaSuccess) {                                                                    \
            fprintf(stderr, "mpgemm: %s failed: %s\n", #x, cudaGetErrorString(e_));               \
            return -2;                                                                              \
        }                                                                                           \
    } while (0)

template <int L>
static int run(int bnn, int m, int n, int k, const void* A, long long lda, const void* B, long long ldb, int lower,
               void* out) {
    const size_t eb = (size_t)(2 * L + 2) * 4;
    const size_t rb = (size_t)(L + 4) * 8;
    if (ensure(0, (size_t)m * k * eb) || ensure(1, (size_t)n * k * eb) || ensure(2, (size_t)m * n * rb)) return -1;
    // A: m rows of k elements, row pitch lda elements
    CK(cudaMemcpy2D(g_buf[0], k * eb, A, lda * eb, k * eb, m, cudaMemcpyHostToDevice));
    if (!bnn) {
        CK(cudaMemcpy2D(g_buf[1], k * eb, B, ldb * eb, k * eb, n, cudaMemcpyHostToDevice));
    } else {
        CK(cudaMemcpy2D(g_buf[1], n * eb, B, ldb * eb, n * eb, k, cudaMemcpyHostToDevice));
    }
    dim3 grid((n + TN - 1) / TN, (m + TM - 1) / TM);
    long long ldbd = bnn ? n : k;
    if (bnn)
        k_gemm<L, true><<<grid, 256>>>(m, n, k, (const uint32_t*)g_buf[0], k, (const uint32_t*)g_buf[1], ldbd, lower,
                                       (uint64_t*)g_buf[2], n);
    else
        k_gemm<L, false><<<grid, 256>>>(m, n, k, (const uint32_t*)g_buf[0], k, (const uint32_t*)g_buf[1], ldbd, lower,
                                        (uint64_t*)g_buf[2], n);
    CK(cudaGetLastError());
    CK(cudaMemcpy(out, g_buf[2], (size_t)m * n * rb, cudaMemcpyDeviceToHost));
    return 0;
}

extern "C" __declspec(dllexport) int mpg_gemm(int L, int bnn, int m, int n, int k, const void* A, long long lda,
                                              const void* B, long long ldb, int lower, void* out) {
    switch (L) {
        case 4: return run<4>(bnn, m, n, k, A, lda, B, ldb, lower, out);
        case 8: return run<8>(bnn, m, n, k, A, lda, B, ldb, lower, out);
        case 10: return run<10>(bnn, m, n, k, A, lda, B, ldb, lower, out);
        case 11: return run<11>(bnn, m, n, k, A, lda, B, ldb, lower, out);
        case 12: return run<12>(bnn, m, n, k, A, lda, B, ldb, lower, out);
        default: return -3;
    }
}

// ---------------------------------------------------------------- tridiagonalisation
// Packed lower symmetric matrix resident on the device; the host drives the
// Householder steps (see linalg::tridiagonalize_gpu).

__host__ __device__ __forceinline__ long long poff(long long k) { return k * (k + 1) / 2; }

template <int L>
__global__ void __launch_bounds__(128) k_matvec(long long i, int spl, const uint32_t* __restrict__ S,
                                                const uint32_t* __restrict__ u, uint64_t* __restrict__ rec) {
    constexpr int EW = 2 * L + 2;
    long long k = blockIdx.x * (long long)blockDim.x + threadIdx.x;
    int s = blockIdx.y;
    if (k >= i) return;
    long long j0 = s * i / spl, j1 = (s + 1) * i / spl;
    Acc<L> acc;
    acc.init();
    for (long long j = j0; j < j1; j++) {
        const uint32_t* e = (j <= k) ? S + (poff(k) + j) * EW : S + (poff(j) + k) * EW;
        acc.add_prod(e, u + j * EW);
    }
    acc.store(rec + (k * spl + s) * (L + 4));
}

template <int L>
__global__ void __launch_bounds__(128) k_update(long long i, uint32_t* __restrict__ S, const uint32_t* __restrict__ u,
                                                const uint32_t* __restrict__ q, const uint32_t* __restrict__ nq,
                                                const uint32_t* __restrict__ nu) {
    constexpr int EW = 2 * L + 2;
    long long idx = blockIdx.x * (long long)blockDim.x + threadIdx.x;
    if (idx >= poff(i)) return;
    long long k = (long long)((sqrt(8.0 * (double)idx + 1.0) - 1.0) * 0.5);
    while (poff(k + 1) <= idx) k++;
    while (poff(k) > idx) k--;
    long long j = idx - poff(k);
    uint32_t* e = S + idx * EW;
    Acc<L> acc;
    acc.init();
    acc.add_elem(e);
    acc.add_prod(u + j * EW, nq + k * EW);
    acc.add_prod(q + j * EW, nu + k * EW);
    acc.result_to(e);
}

static int t_L = 0;
static long long t_n = 0;
static void *t_S = 0, *t_u = 0, *t_q = 0, *t_nq = 0, *t_nu = 0, *t_rec = 0;
static size_t t_rec_cap = 0;

static size_t elb(int L) { return (size_t)(2 * L + 2) * 4; }

extern "C" __declspec(dllexport) int mpg_tri_begin(int L, long long n, const void* packed) {
    if (t_S) return -4;
    size_t eb = elb(L);
    t_L = L;
    t_n = n;
    CK(cudaMalloc(&t_S, (size_t)poff(n) * eb));
    CK(cudaMalloc(&t_u, n * eb));
    CK(cudaMalloc(&t_q, n * eb));
    CK(cudaMalloc(&t_nq, n * eb));
    CK(cudaMalloc(&t_nu, n * eb));
    CK(cudaMemcpy(t_S, packed, (size_t)poff(n) * eb, cudaMemcpyHostToDevice));
    return 0;
}

// download elements [poff(i), poff(i) + len) of the packed matrix
extern "C" __declspec(dllexport) int mpg_tri_get(long long start, long long len, void* host) {
    size_t eb = elb(t_L);
    CK(cudaMemcpy(host, (char*)t_S + start * eb, len * eb, cudaMemcpyDeviceToHost));
    return 0;
}

// u (i elements) -> device u and row i of S; records (i x spl) of p = S u partial sums
extern "C" __declspec(dllexport) int mpg_tri_matvec(long long i, const void* u, int spl, void* rec) {
    size_t eb = elb(t_L), rb = (size_t)(t_L + 4) * 8;
    CK(cudaMemcpy(t_u, u, i * eb, cudaMemcpyHostToDevice));
    CK(cudaMemcpy((char*)t_S + poff(i) * eb, u, i * eb, cudaMemcpyHostToDevice));
    size_t need = (size_t)i * spl * rb;
    if (t_rec_cap < need) {
        if (t_rec) cudaFree(t_rec);
        CK(cudaMalloc(&t_rec, need));
        t_rec_cap = need;
    }
    dim3 grid((unsigned)((i + 127) / 128), spl);
    switch (t_L) {
        case 4: k_matvec<4><<<grid, 128>>>(i, spl, (const uint32_t*)t_S, (const uint32_t*)t_u, (uint64_t*)t_rec); break;
        case 8: k_matvec<8><<<grid, 128>>>(i, spl, (const uint32_t*)t_S, (const uint32_t*)t_u, (uint64_t*)t_rec); break;
        case 10: k_matvec<10><<<grid, 128>>>(i, spl, (const uint32_t*)t_S, (const uint32_t*)t_u, (uint64_t*)t_rec); break;
        case 11: k_matvec<11><<<grid, 128>>>(i, spl, (const uint32_t*)t_S, (const uint32_t*)t_u, (uint64_t*)t_rec); break;
        case 12: k_matvec<12><<<grid, 128>>>(i, spl, (const uint32_t*)t_S, (const uint32_t*)t_u, (uint64_t*)t_rec); break;
        default: return -3;
    }
    CK(cudaGetLastError());
    CK(cudaMemcpy(rec, t_rec, need, cudaMemcpyDeviceToHost));
    return 0;
}

extern "C" __declspec(dllexport) int mpg_tri_update(long long i, const void* q, const void* nq, const void* nu) {
    size_t eb = elb(t_L);
    CK(cudaMemcpy(t_q, q, i * eb, cudaMemcpyHostToDevice));
    CK(cudaMemcpy(t_nq, nq, i * eb, cudaMemcpyHostToDevice));
    CK(cudaMemcpy(t_nu, nu, i * eb, cudaMemcpyHostToDevice));
    long long tot = poff(i);
    unsigned blocks = (unsigned)((tot + 127) / 128);
    const uint32_t *U = (const uint32_t*)t_u, *Q = (const uint32_t*)t_q, *NQ = (const uint32_t*)t_nq,
                   *NU = (const uint32_t*)t_nu;
    uint32_t* S = (uint32_t*)t_S;
    switch (t_L) {
        case 4: k_update<4><<<blocks, 128>>>(i, S, U, Q, NQ, NU); break;
        case 8: k_update<8><<<blocks, 128>>>(i, S, U, Q, NQ, NU); break;
        case 10: k_update<10><<<blocks, 128>>>(i, S, U, Q, NQ, NU); break;
        case 11: k_update<11><<<blocks, 128>>>(i, S, U, Q, NQ, NU); break;
        case 12: k_update<12><<<blocks, 128>>>(i, S, U, Q, NQ, NU); break;
        default: return -3;
    }
    CK(cudaGetLastError());
    return 0;
}

// download the whole packed matrix (reflectors in rows) and free device state
extern "C" __declspec(dllexport) int mpg_tri_end(void* packed) {
    size_t eb = elb(t_L);
    if (packed) CK(cudaMemcpy(packed, t_S, (size_t)poff(t_n) * eb, cudaMemcpyDeviceToHost));
    cudaFree(t_S);
    cudaFree(t_u);
    cudaFree(t_q);
    cudaFree(t_nq);
    cudaFree(t_nu);
    if (t_rec) cudaFree(t_rec);
    t_S = t_u = t_q = t_nq = t_nu = t_rec = 0;
    t_rec_cap = 0;
    return 0;
}

extern "C" __declspec(dllexport) int mpg_sync() {
    CK(cudaDeviceSynchronize());
    return 0;
}

extern "C" __declspec(dllexport) int mpg_info(char* buf, int len) {
    cudaDeviceProp p;
    if (cudaGetDeviceProperties(&p, 0) != cudaSuccess) return -1;
    size_t fr = 0, tot = 0;
    cudaMemGetInfo(&fr, &tot);
    snprintf(buf, len, "%s, sm_%d%d, %.1f/%.1f GB free", p.name, p.major, p.minor, fr / 1e9, tot / 1e9);
    return 0;
}
