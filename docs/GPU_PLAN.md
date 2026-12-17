# GPU (CUDA) port: design and expected gain

Status: **implemented** (`gpu/mpgemm.cu`, `src/gpu.rs`) and used for the
175-decimal run (docs/RESULTS.md §3b). What was built: multiprecision GEMM
(32-bit limbs, per-thread fixed-point accumulators, ~5·10⁹ terms/s at 768-bit
vs ~3·10⁸ on 12 CPU cores), Householder tridiagonalisation with the packed
matrix resident on the device, and a compact-WY eigenvector back-transform.
Eigenvalues (rational QL) stay on the CPU. The original design notes follow.

## Where the time goes

One CTMRG iteration at total size n (sector sizes n0 ≈ 0.59 n, n1 ≈ 0.41 n) does:

| kernel | shape | multiprecision mul-adds (operation-count estimate) |
|---|---|---|
| expansion F·A·F products | 4 products ≈ n0³ + 2·n0²n1 + n1²n0 | ≈ 0.6 n³ |
| eigensolver, Al(0) (n×n) and Al(1) (n0×n0) | Householder tridiagonalisation + QL with vectors | ≈ (4/3 + 3)(n³ + n0³) ≈ 5.2 n³ |
| projection P^T Fl P | 4 products | ≈ 1.5 n³ |
| κ estimator (eq. 24) | 3 products | ≈ 0.4 n³ |

Measured split at n = 859, 512-bit, 6 iterations, 12-core Ryzen 9 9900X:
expansion 7.6 s (6 %), **eigensolver 85.4 s (73 %)**, projection 17.3 s (15 %),
κ 6.8 s (6 %). The eigensolver dominates. Everything else is plain matrix
multiplication. `hsq` prints this split on stderr for every size.

CPU threading is already near its useful limit, at about 14 of 24 hardware
threads busy (12 physical cores, integer-multiply bound). The cheapest CPU win
is algorithmic and applies to the GPU too. Do not accumulate QL rotations into
n×n eigenvectors (≈ 3 n³). Instead, get eigenvalues from QL without vectors
(O(n²)), eigenvectors of the tridiagonal matrix by inverse iteration (O(n²),
fully parallel; gaps ≫ ε at this precision), and back-transform with blocked
Householder reflectors (GEMM-shaped). Expect about 2× on the eigensolver.

## Arithmetic on the GPU

* Represent `MpF<L>` as sign + 32-bit exponent + `2L` 32-bit limbs. 32-bit
  `IMAD.WIDE`/`IMAD.HI` are full-rate integer ops on Blackwell, while FP64 on a
  GeForce part runs at 1/64 rate, so integer limbs are the right choice.
  (Multi-double "expansions" are not.)
* A 448-bit short product needs about 120 32×32→64 multiplies. An RTX 5080 does
  roughly 2.5·10¹³ int32 MAD/s, which bounds it at about 10¹¹ MP mul/s. With
  carry handling, normalisation and alignment, budget **2–5·10⁹ MP mul-adds/s**
  in practice. The CPU code does about 2·10⁷/s/core (≈ 3·10⁸/s on 16
  effective cores), so expect **10–20×** on the matmul-like parts.
* Dot products: give each thread one output element (or a 2×2 tile) and
  accumulate into a **fixed-point long accumulator** (L+3 limbs, window set by
  the row/column maxima computed in a pre-pass). That avoids per-term
  normalisation, which is most of the cost of a floating add.

## Eigensolver on the GPU

Householder + QL is a poor GPU fit because of its long serial chains. Two
options:

1. **Jacobi on a warm start (recommended).** Between CTMRG iterations the
   eigenvectors barely change. Rotate Al into the previous iteration's
   eigenbasis (two matmuls, GPU-friendly). The matrix is then nearly diagonal,
   and a few parallel (round-robin) Jacobi sweeps converge quadratically. Each
   sweep is n/2 independent rotations applied to rows and columns, which is
   GPU-friendly. Expect 2–3 sweeps after warm-up, or about 6–9 n³ ops, all
   parallel.
2. Blocked two-stage tridiagonalisation (dense→band via GEMM, band→tridiagonal
   on CPU) with divide-and-conquer. This is more code and more serial work.

## Memory

At n = 4000 with 576-bit arithmetic (≈ 150 digits), one n×n matrix is about
1.2 GB as packed limbs. Nine or ten resident matrices fit in 16 GB only if the
eigenvector update is streamed in panels. Above n ≈ 4500 the GPU working set
must be tiled through host RAM (PCIe 5 ×16 ≈ 50 GB/s, negligible against
compute time).

## Expected overall gain

With matmuls and warm-start Jacobi both on the GPU: about 10× wall-clock
against the current CPU code at n ≳ 1500. Most of that comes from moving the
eigensolver off its serial paths. The cost table in RESULTS.md is the CPU
baseline; divide its 120–150-digit rows by about 10 for the GPU estimate.
