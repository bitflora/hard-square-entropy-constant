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
different physics. VUMPS on the row transfer matrix was tried as a second
method (§3c). It turns out to converge to the *same* fixed point as CTMRG at
every n, so it checks the code and the n ≤ 1674 values but not the
truncation error. CTMRG on the 45°-rotated lattice (§3d) does truncate a
different object. Run to n = 10 000 it confirms all 175 decimals along a
separate truncation path.

## 3b. κ to 175 decimals

```
κ = 1.5030480824 7533226432 2066329475 5536893857 8103861030 5062028101
      7359338503 9692344038 0463299567 8567766101 9224727949 1496909103
      8548158644 4696382127 4436896155 2406210405 2249543834 61229 …
```

(175 decimals, truncated; [KAPPA.txt](../KAPPA.txt). The next digits of
κ(10000) are …61229|55537 31030 7793…, so digit 175 is 0.55 units of 10⁻¹⁷⁵
away from either rounding boundary.)

Run: resume from the n = 1674 checkpoint at 704-bit (`runs/l11.csv`, CPU,
n = 2000, 2400; `runs/l11g.csv`, GPU, n = 2880 … 4980), then convert to
768-bit and continue to n = 10 000 (`runs/l12.csv`, GPU). Wall time 0.8 h
CPU + 0.7 h + 5.0 h GPU (RTX 5080, Ryzen 9 9900X). One iteration at
n = 10 000 takes ~960 s; the 6.2 GB checkpoint is git-ignored.

| n (n0, n1) | arithmetic | smallest kept a_n | κ(n) − κ(previous n) | 4 log10 a_prev | offset |
|---|---|---|---|---|---|
| 2880 (1710, 1170) | 704-bit | 10⁻³⁵·⁴⁹ | | | |
| 3460 (2051, 1409) | 704-bit | 10⁻³⁶·⁹² | 5.5·10⁻¹⁴¹ | −141.96 | 1.70 |
| 4150 (2462, 1688) | 704-bit | 10⁻³⁸·³⁷ | 1.2·10⁻¹⁴⁶ | −147.68 | 1.74 |
| 4980 (2955, 2025) | 768-bit | 10⁻³⁹·⁸⁵ | 2.2·10⁻¹⁵² | −153.48 | 1.83 |
| 5980 (3548, 2432) | 768-bit | 10⁻⁴¹·³⁷ | 3.0·10⁻¹⁵⁸ | −159.40 | 1.87 |
| 7170 (4253, 2917) | 768-bit | 10⁻⁴²·⁸⁹ | 3.2·10⁻¹⁶⁴ | −165.48 | 1.98 |
| 8300 (4924, 3376) | 768-bit | 10⁻⁴⁴·¹⁴ | 2.9·10⁻¹⁷⁰ | −171.56 | 2.02 |
| 10000 (5935, 4065) | 768-bit | 10⁻⁴⁵·⁷⁶ | 3.2·10⁻¹⁷⁵ | −176.56 | 2.07 |

How the 175 digits are supported:

1. **Truncation.** κ(n) keeps increasing, and each step κ(n) − κ(n_prev)
   follows 4 log10 a_{n_prev} + offset, with the offset drifting smoothly
   (+1.70 → +2.07, about +0.05 per size). For n = 10 000 this predicts
   κ − κ(10000) ≈ 10^(4·(−45.76) + 2.1) ≈ 10⁻¹⁸¹. Later sizes would add a
   geometric tail about 10⁻⁵·⁵ smaller per step. Even an offset of +5 leaves
   the error below 10⁻¹⁷⁸.
2. **Fixed-point convergence.** The last iteration at each 768-bit size
   changed κ by 10⁻¹⁶⁷·⁵ (n = 4980) down to 10⁻¹⁸⁸·⁴ (n = 10 000); see the
   `log10_dk` column.
3. **Precision.** Re-converging n = 4980 at 768-bit moved κ by 6.7·10⁻¹⁶⁷
   relative to the 704-bit value. That is below the 704-bit run's own last
   iteration step (1.3·10⁻¹⁶⁵), so it bounds the 704-bit roundoff at that n.
   At 768-bit there is no higher-precision rerun of n = 10 000 (the GPU
   kernels stop at 12 limbs). The roundoff is bounded indirectly: the
   8300 → 10000 difference (3.2·10⁻¹⁷⁵) continues the offset trend to within
   0.02 in log10, i.e. 5 %. Roundoff noise above ~10⁻¹⁷⁶ in either value would
   break that. The earlier loss pattern (8 digits at n = 310, 22 at n = 1674)
   is consistent with ≲ 50 of the 231 nominal digits lost at n = 10 000.
4. **Code paths.** The GPU code (GEMM, tridiagonalisation, compact-WY
   back-transform) reproduces the CPU code bit for bit on the GEMM tests. A
   full GPU run gives κ(1040) identical to the original CPU run to all 146
   printed digits. The new CPU code (fused accumulator, rational QL)
   reproduces the old code to every printed digit at n = 304 and n = 1040.
5. κ(8300) and κ(10000) agree to 174 decimals, and all earlier digits
   (120-decimal value, Chan–Rechnitzer's 87, Baxter's 43) are unchanged.

The caveats in §3 still apply: these are converged numerical digits from one
method, not a rigorous enclosure.

## 3c. VUMPS cross-check (row transfer matrix)

`--vumps 1` (`src/vumps.rs`) computes κ a second way. It finds the leading
eigenvector of the symmetric row transfer matrix T = D V D as a variational
uniform MPS (VUMPS: Zauner-Stauber et al. 2018, Fishman et al. 2018). Bond
dimension χ takes the role of n. The MPS is written in the same spin-sector
(IRF) form as the CTM: the row is cut through a site, the bond carries that
site's spin, and a step matrix A has a zero (1,1) block. Reflection symmetry
gives A_R = A_Lᵀ, so AC is symmetric and the right environment equals the left
one. Each iteration does the following:

* L ← dominant eigenvector of L ↦ mask(A_Lᵀ L A_L), the T channel (restarted
  Arnoldi; non-symmetric);
* AC ← dominant eigenvector of X ↦ mask(L X L), C ← dominant eigenvector of
  Y ↦ blockdiag(L Y L) (Lanczos);
* C is diagonalised blockwise, and A_L = polar(AC) per column sector (the
  standard U_AC U_Cᵀ choice; the polar factor comes from an eigendecomposition
  of ACᵀAC);
* κ(χ) = λ_AC / λ_C.

The bond grows with the dominant two-site residual projected off A_L, and the
sectors compete by eigenvalue. Each size is converged until |Δκ| < c_min² ·
10⁻³, where c_min/c_max is the smallest kept Schmidt value. This is the same
"3 digits below the truncation error" rule CTMRG uses, since c_min² ≈ a_n⁴.

The code shares the `MpF` arithmetic, the GEMM kernels (CPU and GPU) and the
small dense eigensolver with CTMRG. It does not share the expansion,
projection or eigensolver steps of `ctmrg.rs`, or the eq. (24) estimator.
`scripts/vumps_proto.py` is an f64 numpy prototype of the same equations.

Three implementation details mattered:

* **A_L = polar(AC), not polar(AC C⁻¹).** The second form diverges because it
  amplifies tail errors by 1/c_min, even at 256-bit.
* **Inner tolerances.** The AC and C solves must resolve c_min, so their
  tolerance is below log10 c_min − 6. They need not be tighter than about the
  current gauge error ε_L = ‖AC − A_L C‖ divided by 10³ (3.4× fewer products,
  same κ). The T-channel residual is dominated by tail entries that barely
  affect κ, so it is solved 12 digits looser. A 16-digit loosening moved κ by
  about 10⁻²⁰ relative to the truncation error.
* **Slow modes.** At a few sizes the outer iteration has a slow mode (about
  0.15 digits per iteration). With the production margin these sizes still
  stop after 6–11 iterations.

### Same fixed point as CTMRG

Run tightly converged at 384-bit (`runs/vumps_l6_cmp.csv` against
`runs/ctm_l6_tight.csv`, both with margin −40), VUMPS κ(χ) and CTMRG κ(n)
agree at every n ≤ 33 to 10⁻⁵⁰ … 10⁻⁷⁸. That is the convergence floor of the
runs, 28 to 43 digits below the truncation error. Both runs also choose the
same sector split (n0, n1) at every size. Larger sizes in that run did not
reach the tight target within 40 VUMPS iterations; their differences match
VUMPS's last-iteration change. So the two algorithms solve the same
stationarity equations, as expected: Baxter's variational CTM equations and
the variational-MPS equations for T have the same fixed point (cf. Fishman et
al. 2018). VUMPS therefore cross-checks the implementation, not the CTM
ansatz.

### Production run to n = 1674

512-bit, GPU GEMMs, on the exact CTMRG size schedule of `l7_prod`,
`l8_ext_part1` and `l8_ext` (73 sizes, n = 3 … 1674). The run took 73 min in
total and 22 min at n = 1674 (11 iterations of ~120 s). The same schedule
took CTMRG 42 min on the CPU alone (85 s per iteration at n = 1674). Output is
in `runs/vumps_l8.csv` and `.log`.

| n (n0, n1) | log10 \|κ_V − κ_C\| | log10 (κ − κ_V) |
|---|---|---|
| 422 (249, 173) | −92.3 | −87.3 |
| 781 (463, 318) | −107.2 | −102.9 |
| 1040 (617, 423) | −114.6 | −110.7 |
| 1258 (745, 513) | −120.1 | −116.0 |
| 1522 (902, 620) | −125.8 | −121.4 |
| 1674 (993, 681) | −127.9 | −124.1 |

(κ is the 175-decimal value in KAPPA.txt.)

* The sector split matches CTMRG at all 73 sizes.
* |κ_V − κ_C| sits 4–5 digits below the truncation error at every size.
  That is what two runs each converged 3 digits below it should give. For
  n ≥ 100 the VUMPS value is the lower of the two at every size (35 of 35),
  consistent with both approaching the fixed point from below and stopping
  early.
* κ_V(n) increases monotonically and lies below the 175-decimal κ at every n.
* κ_V(1674) agrees with KAPPA.txt to **124 decimals** (κ − κ_V = 8.3·10⁻¹²⁵)
  and with CTMRG's κ(1674) to 1.3·10⁻¹²⁸.

**What this confirms.** At 512 bits, through n = 1674, the CTMRG code
computes the variational fixed point correctly: projection, eigensolvers,
the eq. (24) estimator and the GPU paths. An implementation with different
equations and eigensolvers reproduces the 120-decimal value of §3. That value
agrees with the 175-decimal one to 124 decimals.

**What it does not.** It says nothing new about the n → ∞ truncation error,
because both methods use the same ansatz at each n. Decimals 125–175 rest
on the CTMRG run of §3b alone. Repeating that with VUMPS would need χ ≈ 10 000
at 768-bit. Each dense χ × χ matrix is then about 11 GB. VUMPS holds A_L, AC
and L plus 7 Krylov vectors, far beyond 32 GB of RAM unless it is restructured
(packed symmetric storage, fewer Krylov vectors). On per-iteration cost it
would be roughly 1.5–3× the 5 h GPU CTMRG run.

## 3d. Rotated-lattice CTMRG (a different truncation)

`--rot 1` (`src/ctmrg_rot.rs`, z = 1 only) runs Baxter's CTM on a different
lattice. Sum out the odd sublattice of Z². Each odd site is the centre of a
diagonal square of four even sites. What remains is a 2-state IRF model on the
even sublattice, whose axes are the diagonals of Z², with face weight

    W(a,b,c,d) = 1 + [a = b = c = d = 0]

and no exclusion between IRF neighbours, which are diagonal in Z². That model
has N/2 faces, so κ = √κ_face. Its corners are wedges bounded by two
*diagonal* rays of Z², with the odd sites inside summed out. Its half-row
states are configurations along a diagonal. These are different matrices from
the axis-aligned CTM of §1–3b, truncated differently, so κ_R(n) approaches κ
along its own path. F(1,1) is no longer zero, and both sectors expand to the
full n states. Each step diagonalises two n × n matrices instead of n × n and
n0 × n0. The equations are in the module comment. `scripts/ctm_rot_proto.py`
is an f64 prototype of them. The rest of the code (`MpF`, GEMMs, the packed
eigensolver, the stopping rule) is shared with `ctmrg.rs`.

### Production run to n = 1674

512-bit, CPU only, the same 73 sizes as the axis CTMRG and VUMPS runs: 28 min
in total, 6.5 min at n = 1674 (5 iterations of 78 s). Output:
`runs/rot_l8.csv`, `.log`, plus `runs/rot_l8_cmp.txt` (`scripts/compare_rot.py`)
and `runs/rot_l8_extrap.txt` (`scripts/rot_extrap.py`). A 384-bit run to
n = 310 (`runs/rot_l6.csv`) agrees.

| n | log10 (κ − κ_C) | log10 (κ − κ_R) | (κ_R − κ_C)/(κ − κ_C) | log10 (κ − E), E = 2κ_R − κ_C |
|---|---|---|---|---|
| 422 | −87.31 | −87.61 | 0.4991 | −90.04 |
| 781 | −102.94 | −103.24 | 0.4983 | −105.41 |
| 1040 | −110.68 | −110.98 | 0.4976 | −113.00 |
| 1258 | −115.95 | −116.25 | 0.4996 | −119.02 |
| 1522 | −121.35 | −121.66 | 0.4995 | −124.34 |
| 1674 | −124.08 | −124.38 | 0.4997 | −127.26 |

(κ = KAPPA.txt, C = axis CTMRG, R = rotated.)

* **It is a different truncation.** κ_R(n) − κ_C(n) is the size of the
  truncation error itself (10⁻¹²⁴·⁴ at n = 1674), not tens of digits below it
  as for VUMPS. The rotated error is very nearly half the axis error at every
  size. The ratio (κ_R − κ_C)/(κ − κ_C) lies in [0.484, 0.4997] for all
  n ≥ 30 and tends to ½.
* **The spectra nearly coincide.** The kept CTM eigenvalues agree to the
  printed two decimals of log10, and the sector split (n0, n1) matches at
  71 of 73 sizes (n = 246 and 669 differ by one state). This is
  expected: both corners are 90° wedges of the same model.
* **Both approach from below, monotonically.** κ_R(n) never decreases over
  the 73 sizes and stays below KAPPA.txt. κ − κ_R(1674) = 4.1·10⁻¹²⁵.
* **The two paths combine.** Because the ratio is close to ½, E(n) = 2κ_R − κ_C
  cancels the leading error and gains about 3 digits. E(n) stays below κ at
  all 35 sizes n ≥ 100. E(1674) matches KAPPA.txt to **127 decimals**
  (κ − E = 5.4·10⁻¹²⁸).

**What this confirms.** Two CTM truncations that keep different corner
matrices converge to the same limit along paths whose errors keep a stable
1 : 2 ratio. Their combination at n = 1674 reproduces the 175-decimal value
to 127 decimals, using no information from n > 1674 and no extrapolation in
n. A fault in KAPPA.txt at decimals 125–127, or a wrong truncation-error
model, would break the ratio. This is the closest the project has to an
independent check of the truncation.

**What it does not.** The ratio ½ is empirical, not proven, so E(n) is not a
bound. Decimals 128–175 needed the larger run below.

### Production run to n = 10 000

The step was reorganised to hold about 2 n² records at its peak instead of
3 n². F is scaled by √A in place to form the Gram matrices, then unscaled.
The Grams and κ are cached, and F is spilled to disk (`HSQ_SPILL=file`) while
the two eigenproblems run. Growth steps are padded with zero-weight states, and
the projection P(a)ᵀ F' P(b) is done in place in row and column blocks
(`HSQ_BLK`, default 1024). At 384 bits the new code reproduces the old run
digit for digit, with the same iterations and splits.

Resumed from the n = 1674 checkpoint with `--gpu 1` (`runs/rot_big.sh`).
704-bit to n = 4980 took 0.9 h and 768-bit from 4980 to 10 000 took 5.5 h,
**6.4 h** in total. n = 10 000 alone took 7 iterations and 2.6 h, about 1.4×
the axis run's cost per iteration. Peak working set was **20.6 GB** at
n = 10 000, logged every 30 s by `runs/rot_mem.ps1` into `runs/rot_mem.log`.
That is 2.0 n² records of 104 bytes. Output: `runs/rot_l11.csv`, `runs/rot_l12.csv` and
their `.log`s, `runs/rot_big_cmp.txt` and `runs/rot_big_extrap.txt`.

| n | log10 (κ − κ_C) | log10 (κ − κ_R) | ratio | decimals of KAPPA.txt matched by R / C / E |
|---|---|---|---|---|
| 2000 | −129.30 | −129.60 | 0.4996 | 129 / 128 / 132 |
| 2880 | −140.26 | −140.56 | 0.4997 | 140 / 139 / 143 |
| 4150 | −151.65 | −151.96 | 0.4995 | 151 / 151 / 153 |
| 4980 | −157.53 | −157.83 | 0.4998 | 157 / 157 / 160 |
| 5980 | −163.50 | −163.80 | 0.4995 | 163 / 163 / 166 |
| 7170 | −169.54 | −169.84 | 0.4998 | 169 / 169 / 172 |
| 8300 | −174.57 | −174.97 | — | 174 / 174 / **175** |
| 10000 | — | — | — | **175 / 175 / 175** |

At n ≥ 8300 the differences fall below the 10⁻¹⁷⁵ truncation of KAPPA.txt,
so the logs and ratios there are no longer meaningful. The comparison uses
the 223-digit CSV values directly. At n = 10 000 the axis value exceeds the
truncated reference (KAPPA.txt − κ_C = −5.55·10⁻¹⁷⁶), so `scripts/rot_extrap.py`
prints `n/a` for that log and ratio.

* **All 175 decimals confirmed.** E(8300) already matches every decimal of
  KAPPA.txt, and κ_R(10 000) alone matches all 175. E(8300) and E(10 000)
  differ by 10⁻¹⁷⁷·⁹. κ_R(10 000) − κ_C(10 000) = 6.7·10⁻¹⁸², so on the
  ½-ratio model the rotated value alone is good to about 10⁻¹⁸¹.
* **Same pattern as to n = 1674.** The ratio stays in [0.4990, 0.4998] up to
  n = 7170, where KAPPA.txt still resolves it. Sector splits match the axis
  run at every size from 2000 to 10 000. κ_R increases monotonically, and
  E stays below κ wherever KAPPA.txt resolves the sign.

So decimals 128–175 now also rest on a second, differently truncated CTM, not
on the axis run alone. Neither run gives a rigorous bound. The agreement
holds because two different truncation paths share a limit at a stable 1 : 2
error ratio.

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
| 175 (done, §3b) | 10 000 | 11 → 12 (768) | **6.5 h** with GPU offload, low-memory code | ~24 GB (estimate) | 6.2 GB |
| 200 | ~17000 | 12 (768) | ~1 month | 370 GB | 20 GB |

**Disk is never the bottleneck.** Keep two or three checkpoints plus CSV logs
(KBs): under 3 GB through 150 digits and about 60 GB at 200. **RAM sets the
wall** for this in-core CPU code at about 150–160 decimals on a 32 GB machine.
Beyond that you need out-of-core panels or a cluster, and the GPU port
(docs/GPU_PLAN.md, about 10×) shortens time but does not remove the memory
wall. Every +25 digits costs roughly 10× in time and 5× in memory. That is the
exp(√D) law of the CTM spectrum, not a property of the implementation.

The table above models the original in-core code. Two later changes moved
those walls, and §3b used them. First, packed symmetric storage, in-place
tridiagonalisation without Q, and the fused accumulator cut RAM to roughly
2 n² records. Second, the GPU offload cut an n = 4980 iteration to ~120 s
(704-bit) and an n = 10 000 iteration to ~960 s (768-bit). Measured scaling
near n = 10 000 is ~n^2.7 per iteration. On this setup 200 decimals
(n ≈ 18 000, 832–896-bit) would take roughly 2 days, about 90 GB of RAM, and new GPU kernels
for 13–14 limbs.

## 5. Not done yet / next steps

* **Integer-relation search: done**, see [ALGEBRAICITY.md](ALGEBRAICITY.md). FLINT LLL on the
  175 digits rules out κ algebraic of degree D with naive height < H_D, for
  example H_2 > 10^56.7, H_10 > 10^14.6, H_40 > 10^2.5. Combined with Svoray
  (arXiv:2608.28332) and exact torus counts: his exceptional set E_2 has no even
  elements (proof) and no element ≤ 30. If it is non-empty, deg κ ≥ 949.
  Combinations with π, log 2, Γ(1/4), … were not tried.
* **Done since:** 175 digits (§3b); VUMPS cross-check to n = 1674 (§3c);
  rotated-lattice CTMRG to n = 10 000, all 175 decimals from a second
  truncation (§3d).
* **Precision cross-check at n = 10 000:** a 832-bit rerun would need
  L = 13 GPU kernels (register pressure) or a CPU run of days.
* **OEIS A085850** could be updated with the Chan–Rechnitzer reference and
  these digits once independently confirmed.
