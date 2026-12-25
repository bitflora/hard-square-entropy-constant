# Is κ algebraic? Svoray (arXiv:2608.28332) and our numerics

Date: 2026-12-18. Paper: Y. Svoray, *The algebraicity problem for hard-core
entropy constants on the discrete hypertori*, arXiv:2608.28332 v2 (Sep 2026).
All 33 pages were read: §1–4 from the HTML, §5 from the PDF text.

Scripts: [`scripts/torus_counts.py`](../scripts/torus_counts.py) (exact
torus counts), [`scripts/algebraic_tests.py`](../scripts/algebraic_tests.py)
(the tests below). Output: [`runs/torus_a2.csv`](../runs/torus_a2.csv),
[`runs/algebraic_tests.txt`](../runs/algebraic_tests.txt).

## Short answer

The question is still open. No finite computation can show κ is
transcendental, and the paper gives no route by which one could. What we did
establish:

1. **A proof (elementary, any d):** for every even n, a_d(n) > κ_d^{n^d}.
   (The non-strict bound is essentially Friedland–Peled 2005; see §1.)
   So Svoray's exceptional set E_d = {n : a_d(n) = κ_d^{n^d}} contains no even
   number. This settles half of the case analysis his §5 leaves open: the
   whole p = 2 branch (Prop 5.5(2), Thm 5.9(3) for p = 2) is vacuous. It also
   closes the gap in his Thm 1.1(b) along even n.
2. **Rigorous, from exact counts:** for 2 ≤ n ≤ 32, a_2(n) − κ^{n²} has sign
   (−1)^n, so E_2 ∩ [1, 32] = ∅. This uses only the exact integers a_2(n) (OEIS
   A027683; we recomputed n ≤ 19) and the 18 rigorously known decimals of κ.
3. **Numerical:** κ is not a root of any integer polynomial of degree D with
   coefficients below H_D. The bound ranges from H_2 = 10^56.8 to
   H_10 = 10^14.6 and H_40 = 10^2.5 (table below). Svoray proves only that κ
   is not a quadratic unit; this table excludes all quadratic irrationals of
   height < 10^56.
4. **Combined with Svoray §5:** if E_2 ≠ ∅, then deg κ ≥ 20. If E_2 contains
   a prime power p^k with p ≤ 31, then deg κ = p^{2k} ≥ 7⁴ = 2401.
5. **Conjecture, strongly supported:** for odd n ≥ 3,
   a_2(n) < λ₀(n)^n < κ^{n²}, where λ₀(n) is the top eigenvalue of the
   width-n periodic transfer matrix. Together with (1) this would give
   E_2 = ∅. Then all of Svoray's §5 is vacuous for hard squares, and his
   Thm 4.15 applies at every n. §5 below reduces this conjecture to one
   clean inequality, (G). (G) is unproved but holds in every test, including
   a directed counterexample search (§5d).

6. **Theorem (2026-12-24, computer-assisted):** a_2(n) < κ^{n²} for all
   sufficiently large odd n, so E_2 is finite. The proof is in
   [ODD_LARGE_N.md](ODD_LARGE_N.md) and does not use (G) or (D). It gives no
   explicit threshold, so the conjecture in (5) stays open for odd n ≥ 33 up to it.

The paper's two transcendence criteria (Cor 4.16) do not hold for κ, at
least numerically, so this route cannot prove transcendence. See the last
section.

## What the paper proves (d = 2 specialisations)

a_d(n) is the number of independent sets of the torus (Z/nZ)^d. For n = 2 the
torus is Q_d, with single edges; for d = 2 that is the 4-cycle, so a_2(2) = 7.
κ_d is the limit of a_d(n)^{1/n^d}, the same as for the open grid. In the
results below, "conditional" means the result assumes κ_d is algebraic.

* **Thm 2.6:** |n^{−d} log a_d(n) − log κ_d| ≤ d log 2 / n. Also
  κ^{n^d} 2^{−d n^{d−1}} ≤ a_d(n) ≤ κ^{(n+1)^d}.
* **Prop 2.13, 2.15:** a_d(n) = tr M_d(n)^n, where M_d(n) is the transfer
  matrix of the (d−1)-torus. Also λ_d(n)^{1/n^{d−1}} → κ_d.
* **Thm 3.4 (Gauss/Dwork-type congruences):** a_d(p) ≡ 1 (mod p) and
  a_d(p^k) ≡ a_d(p^{k−1}) (mod p^k). So a_d(p^k) has a p-adic limit
  κ_d^{(p)} ∈ 1 + pZ_p (Prop 4.1). A prime p is *tame* if
  ν_p(a_d(p^k) − 1) is constant in k. ν_p(a_d(p) − 1) = 1 implies tame. p = 2
  and 3 are always tame (Cor 3.24).
* **Prop 3.15:** the zeta function ∏(1 − x^n)^{−N_d(n)} has radius of
  convergence 0 for d ≥ 2.
* **Thm 4.15 (conditional; deg κ = D, height h₀):** for n ∉ E_d,
  −n^{−d} log|a_d(n) − κ^{n^d}| ≤ D(log 2 + h₀) + D log 2 / n^d, and
  deg a_d(n)^{1/n^d} ≥ (log n − log(2√3 d log 2)) / (D(h₀ + 2 log 2)).
  Both are Liouville-type inequalities.
* **Cor 4.16:** if a_d(n) ≠ κ^{n^d} for all n, and either the quantity
  −n^{−d} log|a_d(n) − κ^{n^d}| tends to ∞ or deg a_d(n)^{1/n^d} stays
  bounded, then κ_d is transcendental.
* **§5, conditional, on E_d:**
  * Prop 5.3: gcd(E_d) > 1.
  * Prop 5.5: E_d contains at most ν_p(a_d(p) − 1) powers of a tame odd p,
    and at most one power of 2.
  * Thm 5.9: if p^k ∈ E_d, then D is a power of p. For p = 2 or 3,
    D = p^{kd}.
  * Thm 5.11: if p^k ∈ E_d, then κ ≡ 1 mod every prime above p.
  * Cor 5.13–5.15: if p^k ∈ E_d, then p ≤ |N(κ − 1)| and
    f ≡ (x − 1)^D (mod p).
  * Prop 5.17: if κ_d is a unit, then E_d = ∅. If κ_d is a quadratic unit,
    then d = 1. This is the content of "κ_d is not a quadratic unit".
  * Props 5.20–5.21 cover Pisot and Salem numbers.
* The paper states that whether κ_d is algebraic for d ≥ 2 stays open. It
  says nothing about the sign of a_d(n) − κ^{n^d}, and it lists no a_2(n)
  beyond n = 3.

Small issues found in the paper:

* The display in Prop 3.26 gives orb_1, but its proof derives p·orb_1.
* Step 7 of the Thm 2.6 proof uses an undefined m.
* Thm 1.1(b), deg → ∞, only follows from Thm 4.15(2) for n ∉ E_d. The result
  below repairs this along even n.

## 1. Theorem: a_d(n) > κ_d^{n^d} for every even n ≥ 2

Write i(G) for the number of independent sets of G. C_n is the n-cycle, with
C_2 = K_2 (Svoray's convention), and P_m is the path on m vertices. For a
finite graph H, S_H is the symmetric 0/1 matrix on Ind(H) with
S_H[I, J] = 1 iff I ∩ J = ∅. This is the transfer matrix of H × (path).

**(a) Cyclic trace bound.** For even n ≥ 2 and nonempty H,
i(C_n × H) = tr S_H^n > μ(H)^n, where μ(H) is the largest eigenvalue of S_H.
The identity is the usual transfer-matrix count. For n = 2 it holds because
S_H is a symmetric 0/1 matrix, so tr S_H² is the sum of its entries.
S_H is real symmetric, so tr S_H^n = Σ μ_i^n ≥ μ^n because n is even. The
inequality is strict for this reason: for v ∈ H, the principal 2×2 submatrix
on {∅, {v}} is [[1,1],[1,0]], which has a negative eigenvalue. By Cauchy
interlacing S_H has a negative eigenvalue μ_−, and μ_−^n > 0.

**(b)** μ(H) = lim_N i(H × P_N)^{1/N}. This holds by Perron–Frobenius: S_H is
irreducible and has S[∅,∅] = 1, so it is primitive.

**(c) Boxes.** i(P_{m₁} × … × P_{m_d}) ≥ κ_d^{m₁⋯m_d}. To see this, tile a
cube of side s = k·m₁⋯m_d by copies of the box. Deleting the edges between
copies can only increase the count, so b_d(s) ≤ i(box)^{s^d/|box|}. Then let
k → ∞; this is Svoray's Step 5 argument, extended from cubes to boxes.

**(d) Induction.** Let X = C_n^j × P_{m_{j+1}} × … × P_{m_d} with n even. We
show i(X) ≥ κ_d^{|X|} by induction on j. The case j = 0 is (c). For j ≥ 1,
write X = C_n × H. Then
i(X) ≥ μ(H)^n = (lim_N i(H × P_N)^{1/N})^n ≥ κ^{n|H|},
by (a), (b) and the induction hypothesis applied to H × P_N, which has j − 1
cyclic factors. For j = d, the last application of (a) is strict:
**a_d(n) > κ_d^{n^d}.** ∎

For d = 1 this is L_n = φ^n + ψ^n > φ^n. The inequality
κ_d ≤ a_d(n)^{1/n^d} for even n is essentially known. Friedland–Peled
(math/0402009, Thms 3.1 and 3.4) prove κ_d^{n^{d−1}} ≤ λ_d(n) for even n by the
same trace bound and induction on dimension, and λ_d(n)^n ≤ a_d(n) is immediate.
Calkin–Wilf (1998) used the d = 2 trace bound. What is new here is the
strictness and its use: it settles Svoray's E_d on the even integers.

**Consequences for the paper.**

* E_d ⊂ odd integers for every d. So the common prime of Prop 5.3 is odd.
* No 2^k lies in E_d. Prop 5.5(2) and the p = 2 case of Thm 5.9(3) are
  vacuous.
* Thm 4.15(2) applies to every even n, so deg a_d(2m)^{1/(2m)^d} → ∞ if κ_d
  is algebraic. This is Thm 1.1(b) along even n.
* The lower bound in Thm 2.6(1) improves to a_d(n) ≥ κ^{n^d} for even n. Then
  0 < n^{−d} log a_d(n) − log κ_d ≤ ((1 + 1/n)^d − 1) log κ_d.

## 2. Exact torus counts a_2(n)

**Prior art:** these are OEIS A027683, whose b-file (R. Matsuo) goes to n = 32.
Our values for 2 ≤ n ≤ 19 agree with it (the OEIS has a(1) = 1; Svoray sets 2).
[`scripts/torus_signs.py`](../scripts/torus_signs.py) checks the b-file against
the rigorous bounds on κ: a_2(n) − κ^{n²} has sign (−1)^n for 2 ≤ n ≤ 32
([`runs/torus_signs.txt`](../runs/torus_signs.txt)). We did not recompute
n = 20…32, but those values pass all the congruences below.

Computed as tr T_n^n, where T_n is the transfer matrix on Ind(C_n), of size
equal to the Lucas number L_n. The arithmetic is modulo 11–13 primes of
about 20 bits each, with float64 BLAS, recombined by CRT. n = 19 takes 3 min.
Brute force over all 2^{n²} subsets agrees for n = 2…5. Svoray's congruences
hold:

* a_2(p) ≡ 1 (mod p) for every p ≤ 19.
* a_2(4) ≡ a_2(2) (mod 4), a_2(8) ≡ a_2(4) (mod 8),
  a_2(16) ≡ a_2(8) (mod 16), and a_2(9) ≡ a_2(3) (mod 9).
* a_2(5) ≡ 6 (mod 25), as Prop 3.25 predicts.

```
 n  a_2(n)                                                            eps_n = a_2(n)/κ^{n²} − 1
 1  2                                                                  +3.306e-01
 2  7                                                                  +3.715e-01
 3  34                                                                 −1.316e-01
 4  743                                                                +9.502e-02
 5  25531                                                              −3.895e-02
 6  2406862                                                            +2.430e-02
 7  464483559                                                          −1.076e-02
 8  213256442503                                                       +6.093e-03
 9  215560806324388                                                    −2.835e-03
10  498819827260367617                                                 +1.512e-03
11  2590618817013278596997                                             −7.233e-04
12  30496896080418683388380966                                         +3.726e-04
13  809724336154415150287031740151                                     −1.807e-04
14  48609694845429192825410114233405807                                +9.122e-05
15  6589876632329358971395398453738256596574                           −4.453e-05
16  2018670118781080042934952855192359574137313799                     +2.220e-05
17  1396869495502234652346437040112694725045491771687857               −1.086e-05
18  2183803065364556860388163846307080855260586004622618563408         +5.374e-06
19  7712698030042674067107727816310797801482842162595818856783532983   −2.631e-06
```

ε_n alternates strictly in sign, and |ε_{n+2}/ε_n| → 0.242, so ε_n ≈ 2·(−0.492)^n.
The even-n signs are the theorem above. For odd n ≤ 19, |ε_n| ≥ 2.6·10⁻⁶,
while the 18 rigorous decimals of κ (Chan–Rechnitzer bounds) fix κ^{n²} to
relative error < 10⁻¹⁵. So **a_2(n) ≠ κ^{n²} for n ≤ 19 is rigorous.**
With the OEIS values the same argument reaches n = 32.

**Integer powers.** Using our 175 digits, κ^m is at least 2.75·10⁻⁵ from the
nearest integer for every m ≤ 939. Any n ∈ E_2 would need κ^{n²} = a_2(n) ∈ Z,
so E_2 ∩ [1, 30] = ∅ numerically (superseded by the rigorous n ≤ 32). The minimum falls at m = 289 = 17². That
is a coincidence: κ^{289} ≈ 10^{51} and is not close to a_2(17).

**Where the alternation comes from.** Write a_2(n) = λ₀^n (1 + Σ_{i≥1} (λ_i/λ₀)^n)
for T_n. Dense eigenvalues for n ≤ 18 show the following.

| n | λ₀^{1/n}/κ − 1 | λ_min/λ₀ (mult.) | λ₁/λ₀ |
|---|---|---|---|
| 16 | +4.32e-08 | −0.47910 (1) | 0.217 |
| 17 | −1.89e-08 | −0.46856 (2) | 0.210 |
| 18 | +8.28e-09 | −0.47910 (1) | 0.220 |

Two terms contribute with the same sign:

* λ₀(n)^{1/n} − κ alternates in sign. For even n it is positive; that is
  step (a)–(d).
* The most negative eigenvalue (ratio ≈ −0.47 to −0.48, the staggered mode)
  enters as (λ_min/λ₀)^n.

For odd n both are negative: the odd ring frustrates the two-sublattice
pattern. Hence:

**Conjecture.** For odd n ≥ 3, a_2(n) < λ₀(n)^n < κ^{n²}. Combined with
the theorem, this gives E_2 = ∅. The first inequality is tr T_n^n < λ₀^n; the
paper notes it at n = 3 (Rem 2.16: 34 < 36.03). It holds numerically for all
odd 3 ≤ n ≤ 19: a_2(n)/λ₀^n − 1 = −5.6e-2, −1.8e-2, …, −5.4e-6, −1.3e-6. The second inequality says the odd-circumference cylinder has
strictly smaller entropy per site than the plane. It holds for odd 5 ≤ n ≤ 17,
where |λ₀^{1/n}/κ − 1| decays like 0.43^n.

## 3. LLL: no low-degree, low-height algebraic κ

The lattice has rows (e_i, round(C κ̃^i)) for i = 0…D. Here κ̃ is our
175-digit value, trusted to 10⁻¹⁷², and C ≈ 1/(10⁻¹⁷² D κ^D). Reduce with
FLINT LLL. Any integer polynomial P with P(κ) = 0 and coefficients ≤ H gives a
lattice vector of length ≤ H·√(D + 1 + E²), where E bounds the rounding and
precision error. Every nonzero lattice vector has length
≥ min_i |b_i*| (exact Gram–Schmidt). Hence H ≥ H_D:

```
 D   H_D        D   H_D        D   H_D        D   H_D
 1   10^85.2   11   10^13.3   21   10^6.48   31   10^3.85
 2   10^56.8   12   10^12.1   22   10^6.13   32   10^3.62
 3   10^42.2   13   10^11.1   23   10^5.80   33   10^3.49
 4   10^33.3   14   10^10.3   24   10^5.52   34   10^3.31
 5   10^27.7   15   10^9.59   25   10^5.21   35   10^3.18
 6   10^23.5   16   10^8.93   26   10^4.95   36   10^3.00
 7   10^20.6   17   10^8.34   27   10^4.66   37   10^2.92
 8   10^18.1   18   10^7.81   28   10^4.47   38   10^2.77
 9   10^16.2   19   10^7.33   29   10^4.20   39   10^2.60
10   10^14.6   20   10^6.87   30   10^4.03   40   10^2.54
```

D·log₁₀ H_D peaks at about 146 near D = 10. The exclusion is roughly
"D·log₁₀ H ≲ 145 – 100". Chan–Rechnitzer's ISC search at 88 digits found
nothing. This is the same test, about twice as strong.

**Combined with E_2.** If n ∈ E_2, then κ is a root of x^{n²} − a_2(n), so
every conjugate of κ has modulus κ. Its monic minimal polynomial of degree D
then has coefficients ≤ max_j binom(D, j) κ^j < (1 + κ)^D. The script
computes this cap exactly (10^{6.8} at D = 19, 10^{7.2} at D = 20). For
D ≤ 19 the cap is below H_D, so **E_2 ≠ ∅ ⇒ deg κ ≥ 20** (numerical).

**Combined with tameness.** ν_p(a_2(p) − 1) = 1 for every prime p ≤ 31
(exact). So these primes are tame, and Cor 5.8 gives
deg a_2(p^k)^{1/p^{2k}} = p^{2k}. If p^k ∈ E_2 with p ≤ 31, then p is odd (§1)
and p^k ≥ 33 (§2), so D = p^{2k}. The smallest option is p^k = 49, D = 2401.
The others are 81 → 6561, 121 → 14641, 125 → 15625, 169 → 28561. Any other
element of E_2 is odd and ≥ 33. By Prop 5.3, all elements of E_2 share an
odd prime.

## 4. Why this route cannot reach transcendence

Cor 4.16 needs one of two things:

* −n^{−2} log|a_2(n) − κ^{n²}| → ∞. Numerically
  |a_2(n) − κ^{n²}| ≈ 2·0.49^n·κ^{n²}, so the quantity tends to −log κ < 0.
  It is bounded, exactly as Thm 4.15(1) predicts for algebraic κ, so this
  says nothing either way.
* bounded deg a_2(n)^{1/n²}. The degrees are maximal (p^{2k} at tame prime
  powers, Cor 5.7–5.8), so they are unbounded.

Both criteria fail. The paper's arithmetic constraints only bite if E_2 ≠ ∅,
and everything above says E_2 = ∅. Proving E_2 = ∅ (the conjecture in §2)
would make §5 vacuous for hard squares. It would *not* decide algebraicity.

Deciding algebraicity would need a different kind of input: an exact
structure (as for hard hexagons) or a transcendence measure. Neither is in
sight. The most useful thing numerics can add is a stronger exclusion table:
more digits push H_D up, at 175 → N digits, about H_D^{N/175}.

## 5. Odd n: reduction to an odd-cycle trace inequality (attempted proof)

Tests: [`scripts/odd_trace_tests.py`](../scripts/odd_trace_tests.py), output
in [`runs/odd_trace_tests.txt`](../runs/odd_trace_tests.txt).

Notation as in §1: S_H is the disjointness matrix on Ind(H) and μ(H) its top
eigenvalue. For every n ≥ 2, i(C_n □ H) = tr S_Hⁿ. For even n, tr S_Hⁿ > μⁿ
(step (a)). The odd-n statement we need is the mirror image:

> **(G)** For every graph H and every odd n: i(C_n □ H) = tr S_Hⁿ ≤ μ(H)ⁿ,
> with strict inequality when H is nonempty. Equivalently, the eigenvalues
> of S_H other than μ have Σ_{i≥1} μ_iⁿ ≤ 0.

**Proposition (proved).** Suppose (G) holds for H = P_N (every N) and for
H = C_n. Then a_2(n) < κ^{n²} for that odd n.

*Proof.*
1. Let T_n = S_{C_n} be the periodic row transfer matrix and λ₀(n) its top
   eigenvalue. By Perron–Frobenius,
   λ₀(n) = lim_N i(C_n □ P_N)^{1/N} = lim_N (tr S_{P_N}ⁿ)^{1/N}.
2. By (G) for P_N this is ≤ lim_N μ(P_N)^{n/N} = κⁿ, since
   μ(P_N)^{1/N} → κ (Fekete, as in §1(c)).
3. Then a_2(n) = tr T_nⁿ < λ₀(n)ⁿ ≤ κ^{n²}, using strict (G) for H = C_n. ∎

Together with §1, (G) would give E_2 = ∅. The same induction as §1(d), run
with "≤" and the limits taken last, gives a_d(n) < κ_d^{n^d} for odd n in
every d. That version is only sketched here.

For H = K₁, (G) reads L_n = φⁿ + ψⁿ < φⁿ, which holds because ψ < 0 and n is
odd. It also holds for disjoint unions (tr is multiplicative) and for
H = K₂, K₃ by hand.

**Evidence that (G) is true, and how general it is.** All tests are over
odd n ≤ 41.

| family | result |
|---|---|
| H = P₁…P₁₄, C₃…C₁₄, grids up to 4×4 | holds |
| 3000 random graphs, up to 9 vertices | holds |
| 1000 random simplicial complexes, many not flag (not of the form Ind(H)), up to 2500 faces | holds; largest excess −3.5·10⁻³⁷ |
| families not closed under subsets: rows + columns of a k×k grid, with or without ∅ | **fails**: excess 1.0, 0.05–0.25 at n = 3, and 3·10⁻¹¹ for k = 5 with ∅ and the singletons added |
| the closure under subsets of those same families | holds |

So the natural general form is:

> **(D)** For every simplicial complex Δ (a family of sets closed under
> subsets, including ∅), the disjointness matrix M_Δ has
> tr M_Δⁿ ≤ ρ(M_Δ)ⁿ for all odd n.

Closure under subsets is essential, but being of the form Ind(H) is not.
Tensor powers of any nonnegative indefinite 2×2 matrix, such as
[[1,b],[b,0]] for hard-core at other activities or [[1,1],[1,c]] with
0 < c < 1, gave no violations either.

**Proof attempts, and why each failed.**

* *Eigenvalue pairing:* match each positive μ_i (i ≥ 1) to a negative
  eigenvalue at least as large in modulus. **False.** For example, the
  ≤ 2-subsets of [10] have 45 positive eigenvalues besides the top one and
  only 10 negative ones. The odd power sums still come out negative, so the
  mechanism is cancellation across the whole spectrum, not termwise.
* *Inertia:* write M_Δ = Y·diag((−1)^{|K|})·Yᵀ, with Y_{IK} = [K ⊆ I]
  unitriangular (inclusion–exclusion). Then M_Δ has exactly #{even faces}
  positive and #{odd faces} negative eigenvalues. This is true but does not
  control the sizes.
* *Induction on faces:* the defect ρⁿ − tr M_Δⁿ never decreased in 35 553
  single-face additions (n = 3, 5, 9). It is 0 at Δ = {∅}, so proving this
  monotonicity would prove (D).
  * Vertex decomposition: with Δ = del(v) ∪ v∗lk(v), the nonzero spectrum
    of M_Δ equals that of (A ⊗ M_del)(I ⊕ P_lk). Here A = [[1,1],[1,0]] and
    P_lk is the 0/1 diagonal selecting lk(v) ⊆ del(v). So adding a face
    means growing P by one entry.
  * The obvious continuous version (let that entry run from 0 to 1) is
    monotone iff the **local** inequality (Mⁿ)_{II} ≤ ρⁿ x_I² holds, with x
    the Perron vector. That local inequality is **false**: it fails for
    Ind(C₁₃) and Ind(C₁₄) at n ≥ 13 (relative excess up to 2.9·10⁻¹², from
    exact diagonals and a 300-bit Perron vector). So any monotonicity proof
    has to use the discrete step, not a derivative.
* *Splicing / lift inequalities:* (G) is equivalent to
  i(C_n □ H)^m ≤ i(C_{mn} □ H) for all even m. For m = 2 and bipartite H,
  C_{2n} □ H is the bipartite double cover of C_n □ H. So Zhao's
  i(G)² ≤ i(G × K₂) gives the m = 2 case, but nothing beyond it.
* *Rayleigh quotients with a fixed test vector:* these can only work for
  small n. For large n, tr Mⁿ/ρⁿ → 1, while any fixed non-Perron vector
  loses a constant factor.

**Status.** The odd-n conjecture is now a consequence of (D), a clean
statement about simplicial complexes with no hard-square specifics. It has
no proof yet and no counterexample, and a search found no statement of it in
the literature. The most promising route is the face-monotonicity of the
defect, which held in every test.

### 5b. The induction step, made precise

Add one face σ ≠ ∅ to a complex Δ, keeping it a complex. Scale σ's row and
column by s ∈ [0, 1]:
M(s) = [[M_Δ, s·b], [s·bᵀ, 0]], with b = 1{J ∈ Δ : J ∩ σ = ∅}.
At s = 0 the spectrum is that of M_Δ plus a 0; at s = 1 it is M_{Δ∪σ}.

**Lemma (proved).**
1. d/ds tr M(s)ⁿ = (2n/s)·(M(s)ⁿ)_{σσ} for every n.
2. A simple eigenvalue ν with unit eigenvector x moves as dν/ds = 2ν x_σ²/s.
   So positive eigenvalues only rise and negative ones only fall as the face
   is switched on. Faces push the spectrum outward.
3. Hence, for the defect d(s) = ρ(s)ⁿ − tr M(s)ⁿ:
   d′(s) = (2n/s)·[ρⁿ x₀,σ² − (M(s)ⁿ)_{σσ}], where x₀ is the Perron vector.

*Proof.* Let D be the projection onto σ. Then s·∂M/∂s = DM + MD, because
M_{σσ} = 0. So d/ds tr Mⁿ = n·tr(Mⁿ⁻¹ ∂M/∂s) = (2n/s)(Mⁿ)_{σσ}. Hellmann–
Feynman gives dν/ds = 2x_σ(bᵀx_Δ), and the σ-row of Mx = νx gives
s·bᵀx_Δ = νx_σ. Finite differences agree to 6+ digits. ∎

So (D) follows, by induction from Δ = {∅} (where d = 0), from:

> **(L′)** For every complex Δ, every face σ that can be added, every
> s ∈ (0, 1] and every odd n: (M(s)ⁿ)_{σσ} ≤ ρ(s)ⁿ·x₀,σ(s)².
> Equivalently, the spectral measure of M(s) at σ, minus its Perron atom,
> has nonpositive odd moments.

For n = 1, (L′) is trivial because M_{σσ} = 0.

**This explains §5's failed local inequality.** In Ind(C₁₄), the inequality
(Mⁿ)_{II} ≤ ρⁿx_I² fails at n = 13 at exactly **one** of the 843 faces,
namely I = ∅, which is never the face being added. Tests (section 6 of the
script, odd n ≤ 21) found:

* at the nonempty faces of 403 complexes, including Ind(P₁₂), Ind(C₁₃) and
  Ind(C₁₄): no violation;
* for 1200 triples (complex, removable maximal face σ, s ∈ [0.05, 1]),
  (L′) at the added face: no violation.

The worst relative excess is 0 to float precision (equality only in the
limit n → ∞).

**Where this leaves the proof.** The induction now needs one local, spectral
fact. The resolvent at σ is
((z − M(s))⁻¹)_{σσ} = 1/(z − s²·G_b(z)), with G_b(z) = bᵀ(z − M_Δ)⁻¹b.
So (L′) is a statement about how this one-step continued fraction transforms
the spectral measure of the vector b, which is the indicator of the induced
subcomplex Δ[V∖σ]. The obvious inductive hypothesis, "non-top odd moments
≤ 0 for indicators of subcomplexes", is false: b = e_∅ is exactly the ∅
case above. So any proof has to use the extra structure that comes from σ
being addable. Every facet τ = σ∖v lies in Δ, so b ≤ row_τ(M_Δ) entrywise,
and b contains ∅. No proof of (L′) yet.

### 5c. Attempt at (L′): proved identities, adversarial tests, dead ends

**Proved identities** (exact; also checked numerically).

* *Factorization through N ⊕ (−N).* Adding a vertex v with link weights
  w ∈ [0, 1] (w = 1 on lk(v), 0 elsewhere, for a genuine complex) gives
  N′ = [[N, ND], [DN, 0]] with D = diag(√w). Then
  N′ = Y·(N ⊕ −N)·Yᵀ, where Y = [[I, 0], [D, D]]. This comes from
  A = L·diag(1, −1)·Lᵀ (inclusion–exclusion). So the nonzero spectrum of N′
  is that of G^{1/2}(N ⊕ −N)G^{1/2}, with G = YᵀY ⪰ 0.
* *Word expansion.* With B = ND²:
  tr N′ⁿ = Σ_{S ∈ Ind(C_n)} tr ∏_t (N if t ∉ S, B if t ∈ S).
  The no-two-adjacent-B rule comes from the nilpotent 2×2 factor in the
  expansion of (N ⊕ −N)G. It is the hard-core constraint on the new vertex's
  time pattern, and it is the only place where n odd enters.
* *Uniform-weight step (proved).* If D² = cI (a cone at activity c), then
  tr N′ⁿ = (λ₊ⁿ + λ₋ⁿ)·t, with t = tr Nⁿ, and ρ′ = λ₊ρ, where
  λ± = (1 ± √(1 + 4c))/2. Since λ₋ < 0 and n is odd,
  d(N′) = λ₊ⁿ·d(N) + |λ₋|ⁿ·t.
  * If t ≥ 0, then d(N′) ≥ λ₊ⁿ·d(N) ≥ 0.
  * If t < 0, then d(N′) = λ₊ⁿρⁿ − (λ₊ⁿ − |λ₋|ⁿ)·t > 0.

  So (D) is preserved under joins with a weighted vertex. The open case is
  non-uniform weights: links that are proper subcomplexes.

**Adversarial tests of (L′)** (script section 7). None found a violation;
the worst excess is −10⁻¹⁵ to −10⁻¹³, i.e. ≤ 0 to float precision.

* *Small-s limit.* As s → 0, (L′) reduces to
  bᵀM^{m}b ≤ ρ^{m}(b·u₀)² for odd m. The ∅-type failure would need
  b = e_∅. That happens for Δ = ∂(simplex), σ = the simplex; tested for
  k = 2…12 vertices, no violation.
* *Ind(C_n) plus an edge face {i, i+1}.* This is the only kind of face that
  can be added to Ind(C_n); there b = 1_{Ind(P_{n−2})}. Tested for
  n = 5…16, at s ∈ [10⁻³, 1], for odd n ≤ 39.
* *Grids Ind(3×3), Ind(3×4), Ind(4×4)* plus edge faces.
* *Weighted recursive class 𝒦.* Start from [1] and apply N ↦ Y(N ⊕ −N)Yᵀ
  with arbitrary real weights w ∈ [0, 1]. This class contains all complexes.
  Over 400 random members, (D) holds, and the local inequality holds at
  every live non-root coordinate.

So the natural fully continuous statement is:

> **(K)** For every N ∈ 𝒦 and odd n: tr Nⁿ ≤ ρⁿ. Moreover
> (Nⁿ)_{kk} ≤ ρⁿ x_k² at every coordinate except the root.

By Lemma 5b, the "local" half of (K) at the new coordinates implies the
"trace" half for the next level.

**Dead ends.**

* *FKG.* For bipartite H (which covers P_N), the time chain of the hard-core
  model is antimonotone in the sublattice-flipped order. So every increasing
  f has Cov(f(X₀), f(X_n)) ≤ 0 for odd n. That controls the odd moments
  of increasing vectors only. The trace would need the identity on 1^⊥ to
  be a positive combination of (centered increasing)⊗(centered increasing),
  and that already fails for P₂: Ind(P₂) is a 3-chain in the flipped order,
  and nested up-sets are positively correlated.
* *Seam decorrelation.* For C_n □ P_N with n odd, the seam constraints are
  decreasing on A-rows and increasing on B-rows. Harris gives
  i(odd) ≤ i(A-seam)·i(B-seam)/i(free). In the additive approximation this
  reduces back to the same inequality, so it is circular.
* *Cylinder superadditivity* λ₀(T_n)λ₀(T_m) ≤ λ₀(T_{n+m}). It is plausible
  for n, m odd but false for n, m even, so it cannot be iterated to the limit.

**Status.** The chain (K)/(L′) ⇒ (D) ⇒ (G) ⇒ a₂(n) < κ^{n²} for odd n is
complete apart from (L′). (L′) survives every adversarial family tried. The
reformulation most likely to admit a proof is the resolvent form,
((z − M(s))⁻¹)_{σσ} = 1/(z − s²G_b(z)), together with the word expansion
above. It needs a positivity statement about how a one-step continued
fraction acts on spectral measures of the special vectors b.

### 5d. Weighted form of (D), a directed search, and a density criterion

Date: 2026-12-24. Scripts:
[`scripts/weighted_trace_search.py`](../scripts/weighted_trace_search.py) and
[`scripts/cylinder_density.py`](../scripts/cylinder_density.py). Output:
[`runs/weighted_trace_search.txt`](../runs/weighted_trace_search.txt) and
[`runs/cylinder_density.txt`](../runs/cylinder_density.txt).

For w: Δ → [0, ∞) let M_w = W^{1/2} M_Δ W^{1/2}, W = diag(w). Call w
*decreasing* if I ⊆ J implies w(I) ≥ w(J).

> **(D_w)** For every complex Δ, every decreasing w and every odd n:
> tr M_wⁿ ≤ ρ(M_w)ⁿ.

**Proposition (proved).** For each odd n ≥ 3, (D) for all complexes implies
(D_w) for all complexes and decreasing weights. The converse is w = 1, so the
two are equivalent.

*Proof.* Both sides are continuous in w and homogeneous of degree n, so we may
take w integer-valued and not identically 0.
1. *Layers.* Let T = w(∅) = max w and Δ_t = {I : w(I) ≥ t} for 1 ≤ t ≤ T.
   Each Δ_t is a nonempty subcomplex, and w(I) = #{t : I ∈ Δ_t}.
2. *Junk vertices.* For m ≥ 1 take new vertices u_{t,i} (1 ≤ i ≤ m) and let
   Δ^(m) = Δ ∪ {I ∪ {u_{t,i}} : I ∈ Δ_t}. This is a complex. Faces I ∪ {u}
   and J ∪ {u′} are disjoint iff I ∩ J = ∅ and u ≠ u′.
3. *Spectrum.* Let A be the disjointness matrix of Δ^(m). It commutes with
   permuting the i within each layer t.
   * Vectors supported on the new faces of layer t with sum zero over i: A acts
     as −M_{Δ_t}, with m − 1 copies of it.
   * The symmetric part has a dimension independent of m. There A is
     m·C + O(√m), where C has the nonzero spectrum of M_w: with
     R[(I,t), J] = δ_{IJ} for I ∈ Δ_t we have C = R M_Δ Rᵀ and RᵀR = W.
     The O(√m) is the coupling to the old faces, and the same-u correction
     is O(1).
4. *Limit.* Hence ρ(A)/m → ρ(M_w), and
   tr Aⁿ/mⁿ = tr M_wⁿ + O(m^{−1/2}) + O(m^{1−n}) → tr M_wⁿ.
   Apply (D) to Δ^(m) and let m → ∞. ∎

Consequences:

* (D) at activity 1 implies (D) at every activity z ∈ [0, 1], with
  w(I) = z^{|I|}.
* The path M(s) of §5b is the case w(σ) = s², w = 1 elsewhere. That w is
  decreasing because σ is maximal. So (D) already implies d(s) ≥ 0 along the
  whole path.
* The k×k rows-and-columns families of §5, which violate the inequality, are
  not limits of decreasing weights: the weight on a row can never exceed the
  weight on its subsets.

**Directed search.** The weights form a continuous family, so we can look for
a counterexample by gradient ascent instead of random sampling. The objective is
G = Σ_{i≥1} r_iⁿ / Σ_{i≥1} |r_i|ⁿ with r_i = μ_i/ρ. It lies in [−1, 1], and
G > 0 would disprove (D).

| family | search | largest G found |
|---|---|---|
| simplices on 3–6 vertices | 20 ascents each, n = 3, 5, 7, 11 | −0.757 (n = 3, 6 vertices) |
| 3×3 and 4×4 rows + columns (closed), Fano plane (closed) | same | −0.846 (n = 3, 4×4) |
| random complexes, 5–9 vertices, ≤ 110 faces | 12 000 ascents, n = 3, 5, 9 | −0.752 (n = 3) |
| k-skeleta of the simplex, w = 1, N = 4, 8, …, 100, every k | exact S_N blocks, n = 3…9 | −0.0044 (n = 3, N = 100) |

No violation. The small |G| in the last row is not a near miss. It comes from
the full simplex, where M is a tensor power and (D) is proved: the excess
tr Mⁿ/ρⁿ − 1 = (1 − φ^{−2n})^N − 1 tends to −1, while the sum of |r_i|ⁿ grows.
On a simplex the best weight found was always w = 1. That does not carry over
to other complexes, where the optimum can beat that of the largest facet.
This is numerical evidence only (float64, local ascent).

**A density criterion for λ₀(n)^{1/n} ≤ κ, n odd.** At activity z let
p_n(z) = (1/n) log λ₀(n, z) on the cylinder C_n × Z, and p(z) = log κ(z) in the
plane, with densities ρ_n = z p_n′ and ρ = z p′. Both pressures are convex in
log z and vanish as z → 0, so p_n(1) = ∫₀¹ ρ_n dz/z and p(1) = ∫₀¹ ρ dz/z.
Therefore:

> If ρ_n(z) ≤ ρ(z) for almost every z ∈ (0, 1], then λ₀(n) ≤ κⁿ.

This would replace (G) for paths, i.e. step 2 of the Proposition in §5. The
other half, a₂(n) < λ₀(n)ⁿ, still needs (G) for C_n.

Numerically, for 3 ≤ n ≤ 16 and ten activities from 0.05 to 3.5, ρ_n increases
along odd n, decreases along even n, and every odd value is at most every even
value (to 10⁻¹³). At z = 1 the bracket is 0.2265699392 (n = 15) <
ρ = 0.2265708155 (Baxter) < 0.2265712223 (n = 16). The even-n monotonicity
fails at z = 3.79, 5 and 8, i.e. from about the critical point
z_c ≈ 3.796 on; the pressures stay ordered at all 13 activities tested. No proof.

**Realistic next target.** Prove the sign for all *sufficiently large* odd n,
which would make E_2 finite. It needs the sign of the leading finite-size
correction, not a uniform inequality.
