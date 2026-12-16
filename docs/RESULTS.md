# Results

All runs used a 12-core AMD Ryzen 9 9900X (24 threads) with 32 GB RAM, CPU only.
Raw CSV and logs are in `runs/`.

## 1. Reproduction of the literature

| check | result |
|---|---|
| Baxter Table 1, n = 2, 3, 5 (tight tolerance, `--sizes 2,3,5 --tol -60`) | 1.502928407121…, 1.503047999056…, 1.503048082474009… match Baxter's 1.502928407, 1.5030479990, 1.50304808247401 |
| Baxter's CTM spectrum (Table 3, n = 48) | our n = 49 has n0,n1 = 29,20 and smallest kept a = 3.2·10⁻¹¹ (Baxter: 29,19 and a₄₉ = 3.19·10⁻¹¹) |
| Baxter's 43 decimals | all 43 reproduced from n = 57 on |
| Chan–Rechnitzer estimate (89 dp) | agrees to **87** decimals from n ≈ 422 on. Their last two digits (…299**65**) should be …299**56**|
| Chan–Rechnitzer lower bound …29947 | below our value, as it must be |
| Liang 2025 bounds (…2947 < κ < …3030 at the 29th–30th decimal) | consistent |

The CTMRG fixed point at each n reproduces Baxter's variational CTM κ(n) to all
the digits he prints. κ is stationary at the variational solution, so the small
CTMRG/variational difference in the matrices enters κ only at second order.
The density ρ is not stationary and converges much more slowly in CTMRG (about
10⁻³⁰ at n = 57). We print it but do not claim digits for it.

## 2. Convergence law

With a_n the smallest kept CTM eigenvalue (largest normalised to 1):

* **error law:** log10|κ(n) − κ| ≈ 4·log10 a_n + 0.6 … 1.1 (the offset creeps up with n). This is Baxter's observation, since κ sees M = A⁴.
* **spectrum:** log10 a_n ≈ 1.06 − 1.43 ln n − 0.396 (ln n)², for n ≥ 60 (max residual 0.08). This is the exp(−c (ln n)²) form, so D digits need n ≈ exp(√(D/c′)): sub-exponential.
* At fixed n, CTMRG converges at about 1.2 digits per iteration from scratch. With warm starts and a per-size target 3 digits below the truncation error, each size needs **4–6 iterations**.
* **precision:** the 384-bit and 448-bit runs agree to 10⁻¹⁰⁷ at every n ≤ 310. About 8 of the 115 nominal digits are lost to roundoff, so pick limbs L ≥ (D + 25)/19.3.

## 3. New digits: κ to 120 decimals

```
κ = 1.5030480824 7533226432 2066329475 5536893857 8103861030 5062028101
      7359338503 9692344038 0463299567 8567766101 9224727949 1496909103 …
```

(120 decimals, truncated. Also in [KAPPA.txt](../KAPPA.txt).) The literature
had 87 correct decimals (Chan–Rechnitzer). Decimals 88–120 are new. The 88th
and 89th are **56**, not the 65 printed in their estimate.

| n (n0, n1) | arithmetic | smallest kept a_n | κ(n) − κ(1674) | 4 log10 a_n + 1 |
|---|---|---|---|---|
| 781 (463, 318) | 448-bit | 10⁻²⁶·⁰² | −1.1·10⁻¹⁰³ | −103.1 |
| 1040 (617, 423) | 512-bit | 10⁻²⁷·⁹⁹ | −2.1·10⁻¹¹¹ | −111.0 |
| 1258 (745, 513) | 512-bit | 10⁻²⁹·³³ | −1.1·10⁻¹¹⁶ | −116.3 |
| 1384 (821, 563) | 512-bit | 10⁻³⁰·⁰¹ | −2.3·10⁻¹¹⁹ | −119.0 |
| 1522 (902, 620) | 512-bit | 10⁻³⁰·⁶⁹ | −4.4·10⁻¹²² | −121.8 |
| 1674 (993, 681) | 512-bit and 640-bit | 10⁻³¹·³⁸ | 0 | −124.5 |

How the 120 digits are supported:

1. **Truncation.** κ(n) increases monotonically, and its distance to the
   final value follows 4 log10 a_n + 1 within 0.4 digits at all 10 sizes from
   n = 669 to 1522. κ(n) never decreases across all 50 sizes run. That puts κ(1674) about 10⁻¹²⁵ below κ. Adding a 10⁻¹²¹
   allowance does not change the 120-decimal truncation.
2. **Precision.** Re-converging n = 1674 from 512-bit to 640-bit arithmetic
   changes κ by 1.0·10⁻¹³². Earlier, 384- and 448-bit runs agreed to 10⁻¹⁰⁷
   for every n ≤ 310.
3. **Second estimator.** The Chan–Rechnitzer variational bound η/ξ (a
   different formula on the same F matrices, power iteration rather than eq. 24)
   matches eq. (24) to 2·10⁻¹¹¹ (n = 781), 8·10⁻¹³⁰ (n = 1522) and 4·10⁻¹³³
   (n = 1674).
4. **Two eigensolvers and two paths.** n ≤ 945 used Householder+QL with full
   vector accumulation. Larger n used QL eigenvalues with inverse-iteration
   eigenvectors. They give identical κ to 107 digits on a shared test sweep,
   and the n = 945 → 1040 handover continues the error law smoothly.
5. **Independent prior work.** Chan–Rechnitzer's MPFR/Eigen code matches us
   to 87 decimals. Their 89-decimal lower bound sits 9.8·10⁻⁸⁹ below our
   value, as it must. Baxter's 43 decimals match exactly.

**What this is not.** It is not a rigorous enclosure. The rigorous digits are
still the 18 decimals from Chan–Rechnitzer's upper bound. η/ξ is a true lower
bound only with certified eigenvalue bounds and directed rounding, which this
code does not do: it truncates and uses Rayleigh quotients. Both of our
estimators come from the same CTM ansatz, so they share the truncation error.
That error is controlled by the smooth, monotone convergence in n and by
agreement with Chan–Rechnitzer's separate code, not by a method with
different physics. A fully independent check at this precision would need a
different contraction scheme (e.g. VUMPS on the row transfer matrix, or CTMRG
on the 45°-rotated lattice). Both would cost the same order as this run.

## 4. Cost to go further (time and disk)

Model, from `python -I scripts/analyze.py runs/l7_prod.csv runs/l8_ext_part1.csv runs/l8_ext.csv`:
* required n from the spectrum fit and error law, with 2 decimals of margin;
* limbs L = ⌈(D+25)/19.27⌉;
* time per iteration extrapolated cubically from the measured 85 s at
  n = 1674, L = 8 (local exponent 2.74 at that n, so cubic is slightly
  pessimistic), scaled by L^1.6;
* 6 iterations per size and sizes growing ×1.2;
* RAM ≈ 11 n² (16+8L) bytes (measured peak at n = 1674: 2.0 GB, model 2.5 GB);
* checkpoint ≈ 0.62 n² (9+8L) bytes.

| target decimals | n needed | limbs (bits) | CPU wall time (this machine) | peak RAM | one checkpoint |
|---|---|---|---|---|---|
| 100 | ~745 | 7 (448) | done: 11 min | 0.4 GB | 20 MB |
| 120 | ~1520 | 8 (512) | done: ~45 min extra | 2.0 GB | 0.1 GB |
| 135 | ~2500 | 9 (576) | ~1.5 h | 6 GB | 0.3 GB |
| 150 | ~4000 | 10 (640) | ~7 h | 17 GB | 0.9 GB |
| 175 | ~8600 | 11 (704) | ~3 days | 85 GB (over 32 GB) | 4.5 GB |
| 200 | ~17000 | 12 (768) | ~1 month | 370 GB | 20 GB |

**Disk is never the bottleneck.** Keep two or three checkpoints plus CSV logs
(KBs): under 3 GB through 150 digits and about 60 GB at 200. **RAM sets the
wall** for this in-core CPU code at about 150–160 decimals on a 32 GB machine.
Beyond that you need out-of-core panels or a cluster, and the GPU port
(docs/GPU_PLAN.md, about 10×) shortens time but does not remove the memory
wall. Every +25 digits costs roughly 10× in time and 5× in memory. That is the
exp(√D) law of the CTM spectrum, not a property of the implementation.

## 5. Not done yet / next steps

* **PSLQ / integer-relation search.** No arbitrary-precision PSLQ is installed
  here (no mpmath or PARI, and nothing was downloaded). With 120 digits, a
  search over algebraic numbers of degree d and height H is meaningful while
  d·log10 H ≲ 110, and so are combinations of standard constants (π, log 2,
  Γ(1/4), Catalan's G, …). Chan–Rechnitzer's ISC attempt at 88 digits found
  nothing.
* **150 digits:** about 7 h on this CPU (`--limbs 10`, resume from
  `runs/l8_n1674.ckpt`, grow to n ≈ 4100). Memory then nears the 32 GB limit.
* **OEIS A085850** could be updated with the Chan–Rechnitzer reference and
  these digits once independently confirmed.
