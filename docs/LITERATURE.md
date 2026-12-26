# Prior art: the hard-square entropy constant κ

Search done 2026-12-16, extended 2026-12-21 to the torus counts and the
even/odd-n inequalities (web search, arXiv, OEIS; not MathSciNet). Papers were read from full text
(PDF → text), not abstracts, unless marked otherwise.

## Bottom line

**The record is not Baxter's 43 decimals.** Chan & Rechnitzer (arXiv:1210.5189,
IEEE Trans. Inf. Theory 60(7):3845–3858, 2014) published a CTMRG **lower bound
with 89 decimals** and an estimate that differs from it only in the last two:

```
lower bound  1.503 048 082 475 332 264 322 066 329 475 553 689 385 781 038 610 305 062 028 101 735 933 850 396 923 440 380 463 299 47
estimate     ...                                                                                                      ...299 65
```

(Table I, "Hard squares, matrix size 256". The same lower bound is repeated in
Table 2 of their upper-bound paper, arXiv:1411.7442.) Their estimate agrees with
all 43 of Baxter's decimals. **OEIS A085850 does not cite it.** The entry still
shows 44 terms (last modified 2026-12-16) and links only Baxter, Finch,
Kotesovec, Liang and MathWorld.

"Matrix size 256" means each sector block. Their lower-bound formalism uses
four n×n matrices F(a,b), so n0 = n1 = 256 and the total is 512. In our
notation (total n = n0 + n1 with Baxter's optimal split, n0/n ≈ 0.59) this
corresponds to n0 = 256 ⇒ n ≈ 430, which our convergence law puts at about
88 digits. That is consistent.

Rigorously known digits: 1.503048082475332264… (18 decimals). This comes from
Chan–Rechnitzer's upper bound 1.503048082475332264519 (n = 30, cylinder
circumference m = 50, about 300 CPU-days) combined with the lower bound. The
lower bound is rigorous given exact arithmetic, since any F gives a bound.
Upper bounds with this method cost exponential time in the number of digits.

## Sources read

| Source | What it gives for κ = κ(1) | Method / notes |
|---|---|---|
| Baxter, *Planar lattice gases with nearest-neighbour exclusion*, cond-mat/9811264, Ann. Comb. 3 (1999) 191 | 1.5030480824753322643220663294755536893857810 (43 dp) | CTM variational equations (8), (24)-style estimator. n = 48 (n0,n1 = 29,19) and later n = 60 at 55-digit precision. Error ≈ largest omitted element of M = A⁴, "somewhat over-confident". Table 1: n = 2: 1.502928407, n = 3: 1.5030479990, n = 5: 1.50304808247401. Table 3 lists the n = 48 CTM spectrum. Also gives density ρ = 0.22657081546271468894199226347129902640080 and correlations satisfying a star–square identity (25). |
| Finch, *Several constants arising in statistical mechanics*, math/9810155 (v3 1999) | ξ = 1.50304808247533226… | Survey. "Essentially nothing is known about the arithmetic character of ξ." Hard hexagons: algebraic (degree-24 minimal polynomial). The critical activity z_c = 3.7962… has no known closed form. |
| Chan, *Series expansions from the CTMRG method: the hard squares model*, arXiv:1107.1677 (J. Phys. A 2012) | none new. It cites Baxter for κ(1) | CTMRG on matrices of *series*, low-density κ(z) to 92 terms. Secs. 3–4 cover unequal sector sizes and block eigenvalues. No high-precision κ(1). |
| Jensen, *Comment on …*, arXiv:1208.1060 | none | Analyses Chan's series: z_d = −0.119338886(5), θ = 5/6. |
| Chan & Rechnitzer, *Accurate lower bounds on 2-D constraint capacities from CTMs*, arXiv:1210.5189 | **89-dp lower bound, estimate …29965** | CTMRG (Nishino–Okunishi) plus a Rayleigh-quotient lower bound κ ≥ η/ξ (eqs. 19–20). C++/Eigen/MPFR, "a few hours to a few days" on desktops. Eigenvalues λ_k ~ exp(−c (ln k)²), so N digits need n ~ exp(√N): sub-exponential. Inverse Symbolic Calculator found no closed form. |
| Chan & Rechnitzer, *Upper bounds … via CTMs*, arXiv:1411.7442 (FPSAC 2015; LAA 555 (2018) 139) | upper bound 1.503 048 082 475 332 264 519 | Collatz–Wielandt and CTM. About 300 CPU-days on WestGrid. Exponential in digits. |
| Friedland, Lundow & Markström (2010), via the above | 15 rigorous digits | Transfer-matrix eigenvalues Λ(28), Λo(36) by matrix compression (200 GB, 40 days). |
| Calkin & Wilf, SIAM J. Discrete Math 11 (1998) | 1.503047782 ≤ κ ≤ 1.5035148 | Transfer matrices. |
| Liang, arXiv:2507.04007 v2 (Aug 2025, no v3 seen) | 1.50304808247533226432206632947 < κ < …33030 (~27 dp) | Exact counts N(m,n) for m+n ≤ 78 (A089980 extended) by tensor contraction, then strip-ratio estimates. Its "more accurate than existing results" compares against bounds, not Baxter or Chan–Rechnitzer. The counts are a useful low-precision cross-check. |
| Nyckees et al., arXiv:2205.02508 (2022) | none | CTMRG for the hard-square phase transition, not κ(1). |
| arXiv:2501.00227 (2025) | none | Tensor-network CSP tutorial that uses hard squares as an example (lattices up to L ≈ 39). |
| Svoray, *The algebraicity problem for hard-core entropy constants on the discrete hypertori*, arXiv:2608.28332 v2 (Sep 2026, math.NT) | κ₂ ≈ 1.503048 only | Arithmetic nature of κ_d (d = 2 is hard squares), not numerics. Counts a_d(n) on the torus (Z/nZ)^d; same limit as the open grid. Thm 2.6: \|n^{−d} log a_d(n) − log κ_d\| ≤ d log 2 / n. Congruences a_d(p^k) ≡ a_d(p^{k−1}) (mod p^k), p-adic limits, tame primes. Conditional results (κ_d algebraic): Liouville bounds (Thm 4.15), and constraints on E_d = {n : a_d(n) = κ_d^{n^d}} (§5: if p^k ∈ E_d then deg κ_d is a power of p, κ_d ≡ 1 above p, …). Not a quadratic unit (Prop 5.17). Algebraicity left open. Read in full (§5 from the PDF). Our follow-up, with a proof that E_d has no even elements, exact a_2(n) for n ≤ 19, and LLL exclusions: [ALGEBRAICITY.md](ALGEBRAICITY.md). |
| Pavlov, *Approximating the hard square entropy constant with probabilistic methods*, arXiv:1011.1983, Ann. Probab. 40 (2012) 2362 (abstract only) | none | Strip entropy differences h_{n+1} − h_n → log κ at least exponentially fast. |
| Friedland & Peled, *Theory of computation of multidimensional entropy…*, math/0402009, Adv. Appl. Math. 34 (2005) 486 (§§1, 3 read) | none | **Prior art for our even-n theorem.** Thms 3.1, 3.4: for symmetric nearest-neighbour SFTs, entropy ≤ normalised log spectral radius on tori with even sides. Gives κ_d^{n^d} ≤ a_d(n), non-strict. Extended to pressure in arXiv:0906.5176. |
| van den Berg & Steif, *Percolation and the hard-core lattice gas model*, SPA 49 (1994) 179 (Thm 2.4 and §3 opening read, OCR) | none | **Prior art for a lemma in our odd-n proof.** 2·Cov(σ_i, σ_j) = ± P(path of disagreement from i to j) for two independent copies on a bipartite graph; FKG in the sublattice-flipped order. |
| Weitz, *Counting independent sets up to the tree threshold*, STOC 2006, 140 (not re-read) | none | Self-avoiding-walk tree; strong spatial mixing for z < 27/16 at degree 4. Used in our odd-n proof. |
| Zhao, *The number of independent sets in a regular graph*, CPC 19 (2010) 315, arXiv:0909.3354 (summary only) | none | i(G)² ≤ i(G × K₂). Our odd-n proof uses the exact identity behind it. |
| OEIS A027683 | none | **Prior art for our a_2(n).** Independent sets of the n×n torus; b-file by R. Matsuo to n = 32. Matches ours for 2 ≤ n ≤ 19. Rectangular tori: A399349. |
| OEIS A085850 | 44 terms (Baxter) | Not updated with Chan–Rechnitzer. |

No 2023–2026 paper was found that computes κ(1) beyond Chan–Rechnitzer.
Searches covered "hard square entropy constant" with 2025/2026, exact digit
strings, "hard squares growth rate", CTMRG/VUMPS/tensor-network high precision,
and citations of Chan–Rechnitzer.

No prior statement was found of the strict even-n inequality, the odd-n trace
conjecture for disjointness matrices of complexes, or the rotated-lattice CTMRG
comparison. (The trace conjecture is false for general complexes and is now kept
only for paths and cycles, see [ALGEBRAICITY.md](ALGEBRAICITY.md) §5.) Svoray's
Rem 2.16 notes the n = 3 case a_2(3) = 34 < λ_2(3)³ ≈ 36.03
of the conjecture. No paper citing Svoray was found.

## Implications for this project

* Baxter's last digits are fine. Chan–Rechnitzer's independent CTMRG/MPFR code
  confirms all 43, and so does ours (see RESULTS.md).
* A new record needs **≥ 90 correct decimals**. This repo reaches 120 (docs/RESULTS.md). PSLQ for "simple closed forms"
  needs many more than that to be meaningful. ISC found nothing at about 88
  digits.
