# GPU (CUDA) port: design and expected gain

Status: **design only, not implemented or benchmarked.** While this work ran,
the RTX 5080 was at 97–99 % utilisation from another job (`mixlab.exe`), so
GPU timings would have been meaningless.

## Where the time goes

One CTMRG iteration at total size n (sector sizes n0 ≈ 0.59 n, n1 ≈ 0.41 n) does:

| kernel | shape | multiprecision mul-adds |
|---|---|---|
| expansion F·A·F products | 4 products ≈ n0³ + 2·n0²n1 + n1²n0 | ≈ 0.6 n³ |
| eigensolver, Al(0) (n×n) and Al(1) (n0×n0) | Householder tridiagonalisation + QL with vectors | ≈ (4/3 + 3)(n³ + n0³) ≈ 5.2 n³ |
| projection P^T Fl P | 4 products | ≈ 1.5 n³ |
| κ estimator (eq. 24) | 3 products | ≈ 0.4 n³ |

The eigensolver dominates (about 70 %). The rest is plain matrix multiplication.
`HSQ` prints the measured split on stderr ("time split: …"); see RESULTS.md.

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
