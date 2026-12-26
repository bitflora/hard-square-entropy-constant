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
4. **Combined with Svoray §5:** if E_2 ≠ ∅, then deg κ ≥ 949 (numerical), and
   deg κ divides n² for every n ∈ E_2. If E_2 contains
   a prime power p^k with p ≤ 31, then deg κ = p^{2k} ≥ 7⁴ = 2401.
5. **Conjecture, strongly supported:** for odd n ≥ 3,
   a_2(n) < λ₀(n)^n < κ^{n²}, where λ₀(n) is the top eigenvalue of the
   width-n periodic transfer matrix (certified for odd n ≤ 19). Together
   with (1) this would give E_2 = ∅. Then all of Svoray's §5 is vacuous for
   hard squares, and his Thm 4.15 applies at every n. §5 below reduces
   a_2(n) < κ^{n²} to one inequality, (G), for paths and cycles. There (G) is
   unproved but holds in every test. For general graphs (G) is **false**, so
   a proof has to use something about paths and cycles.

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

**Integer powers.** Using our 175 digits, trusted to 10⁻¹⁷², κ^m is at least
2.75·10⁻⁵ from the nearest integer for every m ≤ 948. Each m is decided by its own
enclosure of κ^m; m = 949 is the first that the digits do not resolve. Any n ∈ E_2 would need κ^{n²} = a_2(n) ∈ Z,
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

* λ₀(n)^{1/n} − κ alternates in sign. For even n, steps (a)–(d) prove
  λ₀(n) ≥ κⁿ (the strictness in (a) is lost in the limit N → ∞).
* The most negative eigenvalue (ratio ≈ −0.47 to −0.48, the staggered mode)
  enters as (λ_min/λ₀)^n.

For odd n both are negative: the odd ring frustrates the two-sublattice
pattern. Hence:

**Conjecture.** For odd n ≥ 3, a_2(n) < λ₀(n)^n < κ^{n²}. Combined with
the theorem, this gives E_2 = ∅. The first inequality is tr T_n^n < λ₀^n; the
paper notes it at n = 3 (Rem 2.16: 34 < 36.03). It holds for all odd
3 ≤ n ≤ 19: a_2(n)/λ₀^n − 1 = −5.6e-2, −1.8e-2, …, −5.4e-6, −1.3e-6. The
second inequality says the odd-circumference cylinder has strictly smaller
entropy per site than the plane. It holds for odd 3 ≤ n ≤ 19, where
|λ₀^{1/n}/κ − 1| decays like 0.43^n. Both are certified for these n in exact
arithmetic, from the exact a_2(n) and the Chan–Rechnitzer lower bound on κ
([`scripts/odd_trace_counterexamples.py`](../scripts/odd_trace_counterexamples.py),
section 5).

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

**Combined with E_2.** Suppose n ∈ E_2 and let D = deg κ. Then κ is a root of
x^{n²} − a_2(n), so κ is an algebraic integer and every conjugate has modulus κ.

* *Integrality.* The norm of κ is an integer and equals ±κ^D. So **κ^D ∈ Z**.
* *Divisibility.* Let g = gcd(D, n²). By Bézout κ^g is rational, so D ≤ g.
  Hence **D divides n²**, for every n ∈ E_2. In particular D is odd (§1).
* *Bound.* By §2, κ^m ∉ Z for 1 ≤ m ≤ 948. So **E_2 ≠ ∅ ⇒ deg κ ≥ 949**
  (numerical: it assumes that κ is correct to 10⁻¹⁷²).

The first two points are proved and use no digits. The norm argument was suggested by
JfowlerSIAI in PR #2. The LLL table alone gives only deg κ ≥ 20: the monic
minimal polynomial has coefficients ≤ max_j binom(D, j) κ^j < (1 + κ)^D. The script
computes this cap exactly (10^{6.8} at D = 19, 10^{7.2} at D = 20). For
D ≤ 19 the cap is below H_D.

**Combined with tameness.** ν_p(a_2(p) − 1) = 1 for every prime p ≤ 31
(exact). So these primes are tame, and Cor 5.8 gives
deg a_2(p^k)^{1/p^{2k}} = p^{2k}. If p^k ∈ E_2 with p ≤ 31, then p is odd (§1)
and p^k ≥ 33 (§2), so D = p^{2k}. The smallest option is p^k = 49, D = 2401.
The next are 81 → 6561, 121 → 14641, 125 → 15625, 169 → 28561. Any other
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

Tests: [`scripts/odd_trace_tests.py`](../scripts/odd_trace_tests.py) (floating
point), output in [`runs/odd_trace_tests.txt`](../runs/odd_trace_tests.txt).
Exact counterexamples to the general statements:
[`scripts/odd_trace_counterexamples.py`](../scripts/odd_trace_counterexamples.py),
output in [`runs/odd_trace_counterexamples.txt`](../runs/odd_trace_counterexamples.txt).

Notation as in §1: S_H is the disjointness matrix on Ind(H) and μ(H) its top
eigenvalue. For every n ≥ 2, i(C_n □ H) = tr S_Hⁿ. For even n, tr S_Hⁿ > μⁿ
(step (a)). The odd-n statement we need is the mirror image:

> **(G)** For the graph H and odd n: i(C_n □ H) = tr S_Hⁿ ≤ μ(H)ⁿ,
> with strict inequality when H is nonempty. Equivalently, the eigenvalues
> of S_H other than μ have Σ_{i≥1} μ_iⁿ ≤ 0.

We need (G) only when H is a path or a cycle, and there it is open. It is
**not** true for every graph; a counterexample follows below.

**Proposition (proved).** Suppose (G) holds for H = P_N (every N) and for
H = C_n. Then a_2(n) < κ^{n²} for that odd n.

*Proof.*
1. Let T_n = S_{C_n} be the periodic row transfer matrix and λ₀(n) its top
   eigenvalue. By Perron–Frobenius,
   λ₀(n) = lim_N i(C_n □ P_N)^{1/N} = lim_N (tr S_{P_N}ⁿ)^{1/N}.
2. By (G) for P_N this is ≤ lim_N μ(P_N)^{n/N} = κⁿ, since
   μ(P_N)^{1/N} → κ (Fekete, as in §1(c)).
3. Then a_2(n) = tr T_nⁿ < λ₀(n)ⁿ ≤ κ^{n²}, using strict (G) for H = C_n. ∎

For P_N, step 2 uses only the growth rate in N: it needs λ₀(n) ≤ κⁿ and
nothing more. Together with §1, (G) for paths and cycles would give E_2 = ∅.

**The same in every d (proved).** Suppose (G) holds for
H = C_n^{j−1} □ P_m^{d−j}, for all 1 ≤ j ≤ d and all m. Then a_d(n) < κ_d^{n^d}
for that odd n.

*Proof.* Let g_j = lim_m i(C_n^j □ P_m^{d−j})^{1/(n^j m^{d−j})} for 0 ≤ j ≤ d.
The limit exists because i is submultiplicative in each path length, and
g_0 = κ_d. For H as above, (G) and submultiplicativity give
i(C_n □ H) ≤ μ(H)ⁿ ≤ i(H □ P_m)^{n/m}. Take n|H|-th roots and let m → ∞:
g_j ≤ g_{j−1}. For j = d the first inequality is strict and H = C_n^{d−1} does
not depend on m, so a_d(n)^{1/n^d} < μ(H)^{1/|H|} ≤ g_{d−1} ≤ … ≤ g_0 = κ_d. ∎

For H = K₁, (G) reads L_n = φⁿ + ψⁿ < φⁿ, which holds because ψ < 0 and n is
odd. It also holds for disjoint unions (tr is multiplicative) and for
H = K₂, K₃ by hand.

**Evidence, and how general (G) is.** All tests are over odd n ≤ 41.

| family | result |
|---|---|
| H = P₁…P₁₄, C₃…C₁₄, grids up to 4×4 | holds |
| 3000 random graphs, up to 9 vertices | holds |
| 1000 random simplicial complexes, many not flag (not of the form Ind(H)), up to 2500 faces | holds; largest excess −3.5·10⁻³⁷ |
| families not closed under subsets: rows + columns of a k×k grid, with or without ∅ | **fails**: excess 1.0, 0.05–0.25 at n = 3, and 3·10⁻¹¹ for k = 5 with ∅ and the singletons added |
| the closure under subsets of those same families | holds for k ≤ 5, **fails** for larger k (next paragraph) |

These tests suggested the same inequality for all complexes:

> **(D)** The simplicial complex Δ (a family of sets closed under subsets,
> including ∅) has tr M_Δⁿ ≤ ρ(M_Δ)ⁿ for all odd n, where M_Δ is its
> disjointness matrix.

**(G) and (D) are false in general (proved).** Let H = K_k × K_k: the vertices
are the cells of a k × k grid, adjacent when they differ in both row and
column. For every odd n ≥ 3, tr S_Hⁿ/μ(H)ⁿ → 1 + 7⁻ⁿ as k → ∞, so (G) fails at
every odd n ≥ 3 once k is large. Exact integer arithmetic shows how early
(section 1 of the script):

| k | independent sets | odd n checked | tr S_Hⁿ > μ(H)ⁿ certified for |
|---|---|---|---|
| 7 | 1 730 | n ≤ 41 | none |
| 8 | 4 017 | n ≤ 41 | n ≥ 35 |
| 9 | 9 118 | n ≤ 17 | n ≥ 15 |
| 10 | 20 361 | n ≤ 13 | n ≥ 11 |
| 12 | 98 137 | n ≤ 9 | n ≥ 7 |

*Proof.* Cells that pairwise share a row or a column all lie in one row or in
one column. So Ind(H) consists of the subsets of single rows and columns,
which is the last family in the table above. Put q = 2^k and index by the 2kq
pairs (line, subset of that line). This repeats ∅ and the single cells, fewer
than (k + 1)² repetitions in all.

1. Let M₀ have entry 1 between two row sets and between two column sets, and
   3/4 between a row set and a column set. It has rank 2, with eigenvalues
   7kq/4 and kq/4.
2. The disjointness matrix differs from M₀ by a matrix of norm O(√k·q). Within
   one line the difference is a q × q block with entries 0 and −1, of norm
   ≤ q. Between A ⊆ row i and B ⊆ column j it is
   1/4 − [c ∈ A][c ∈ B] = −(α + β + αβ)/4, where c is the common cell and the
   signs α, β = ±1 say whether c ∈ A and c ∈ B. The signs of different cells
   are orthogonal functions on the subsets of a line, so the terms α, β, αβ
   have norms at most √k·q, √k·q, q.
3. Deleting the repetitions is a change of norm O(k^{3/2}·q^{1/2}).
4. By Weyl's inequality μ₀ = μ(H) = 7kq/4 + O(√k·q), μ₁ = kq/4 + O(√k·q), and
   all other |μ_i| are O(√k·q). Since Σ_i μ_i² = tr S_H² ≤ (2kq)², we get
   Σ_{i≥2} |μ_i|ⁿ = O((√k·q)^{n−2}·(kq)²) = o(μ₀ⁿ) for n ≥ 3, while
   (μ₁/μ₀)ⁿ → 7⁻ⁿ. ∎

The mechanism: two sets in different rows never meet, while a set in a row
and a set in a column meet with probability 1/4. So successive time slices
prefer to stay with rows, or to stay with columns, and the second eigenvalue
is large and *positive*. At k = 9 it is +0.113·μ, against −0.094·μ for the most
negative one. For cycles it is the other way round: +0.220 against −0.479 at
n = 18 (§2).

**What survives: bipartite H and large n (proved).** Let H be connected and
bipartite, for example H = P_N. Then S_H has a negative simple eigenvalue that
exceeds in modulus all eigenvalues except μ. So (G) holds for H at all large
odd n. The same follows for every nonempty bipartite H, because the traces are
positive and, like the top eigenvalues, multiply over components.

*Proof.*
1. Let A, B be the two sides. Order Ind(H) by I ≤ J iff I∩A ⊆ J∩A and
   I∩B ⊇ J∩B. This is a distributive lattice. If I∩J = ∅ and I′∩J′ = ∅ then
   (I∨I′)∩(J∧J′) = ∅ and (I∧I′)∩(J∨J′) = ∅. So by the four functions theorem
   S_H maps log-supermodular functions to log-supermodular functions, and its
   Perron vector x, a limit of multiples of S_H^m·1, is log-supermodular.
2. P(I, J) = [I∩J = ∅]·x_J/(μ·x_I) is a Markov chain with eigenvalues μ_i/μ.
   By Holley's inequality P(I, ·) dominates P(I′, ·) when I ≤ I′. So P maps
   increasing functions to decreasing ones.
3. Call f *strict at* (v, K) if v ∉ K, K∪{v} ∈ Ind(H) and f(K) ≠ f(K∪{v}).
   Claim: if f is increasing and strict at (u, K), then Pf is strict at (v, I)
   whenever v = u or v ~ u, v ∉ I, I∪{v} ∈ Ind(H) and I∩K = ∅.
   Take v ∈ A (for v ∈ B reverse the order). P(I∪{v}, ·) is P(I, ·)
   conditioned on v ∉ J, so (Pf)(I) − (Pf)(I∪{v}) is a positive multiple of
   E[f(J) | v ∈ J] − E[f(J) | v ∉ J] under P(I, ·). By Holley there is a coupling
   J′ ≤ J of the second law with the first. With J″ = J′∖N(v) we have
   J′ ≤ J″ ≤ J″∪{v} ≤ J. If the difference were 0, f would be constant between J′
   and J″∪{v}, for every J′ disjoint from I∪{v}. For u = v take J′ = K = J″. For
   u ~ v take J′ = K∪{u} ≤ K ≤ J″. Both contradict strictness at (u, K).
4. A nonconstant f is strict somewhere. Applying the claim first with I = ∅
   and then repeatedly, P^m f is strict at every (v, I) for all m > |V(H)|,
   because H is connected. So −P maps the cone of increasing functions modulo
   constants into itself, and (−P)^m maps its nonzero elements into the
   interior. By Perron–Frobenius for cones, −P has modulo constants a simple
   eigenvalue r > 0 that exceeds the others in modulus. Those eigenvalues are
   −μ_i/μ, i ≥ 1. ∎

This does not cover C_n with n odd, and for P_N the threshold on n may depend
on N, so it does not prove the conjecture.

**Proof attempts, and why each failed.**

* *Eigenvalue pairing:* match each positive μ_i (i ≥ 1) to a negative
  eigenvalue at least as large in modulus. **False.** For example, the
  ≤ 2-subsets of [10] have 45 positive eigenvalues besides the top one and
  only 10 negative ones. The odd power sums still come out negative, so the
  mechanism is cancellation across the whole spectrum, not termwise. Pairing
  also fails for paths and cycles, first for P₆ and C₆ (numerically).
* *Inertia:* write M_Δ = Y·diag((−1)^{|K|})·Yᵀ, with Y_{IK} = [K ⊆ I]
  unitriangular (inclusion–exclusion). Then M_Δ has exactly #{even faces}
  positive and #{odd faces} negative eigenvalues. This is true but does not
  control the sizes.
* *Induction on faces:* the defect ρⁿ − tr M_Δⁿ is 0 at Δ = {∅}, so (D) would
  follow if it never decreased when a face is added. It did not decrease in
  11 851 random single-face additions, each tested at n = 3, 5, 9. But it
  **does decrease** in general, as it must since (D) is false. The smallest
  case we certified is a new isolated vertex added to Ind(C₈) (47 faces), at
  n = 21, 23, 25. For Ind(C₁₂) it already happens at n = 13 (section 3 of the
  exact script).
  * Vertex decomposition: with Δ = del(v) ∪ v∗lk(v), the nonzero spectrum
    of M_Δ equals that of (A ⊗ M_del)(I ⊕ P_lk). Here A = [[1,1],[1,0]] and
    P_lk is the 0/1 diagonal selecting lk(v) ⊆ del(v). So adding a face
    means growing P by one entry.
  * The obvious continuous version (let that entry run from 0 to 1) is
    monotone iff the **local** inequality (Mⁿ)_{II} ≤ ρⁿ x_I² holds, with x
    the Perron vector. That local inequality is **false**: it fails for
    Ind(C₁₃) and Ind(C₁₄) at n ≥ 13 (relative excess up to 2.9·10⁻¹², from
    exact diagonals and a 300-bit Perron vector).
* *Splicing / lift inequalities:* (G) is equivalent to
  i(C_n □ H)^m ≤ i(C_{mn} □ H) for all even m. For m = 2 and bipartite H,
  C_{2n} □ H is the bipartite double cover of C_n □ H. So Zhao's
  i(G)² ≤ i(G × K₂) gives the m = 2 case, but nothing beyond it.
* *Rayleigh quotients with a fixed test vector:* these can only work for
  small n. For large n, tr Mⁿ/ρⁿ → 1, while any fixed non-Perron vector
  loses a constant factor.

**Status.** a_2(n) < κ^{n²} for odd n follows from (G) for paths and cycles,
which is open: no proof and no counterexample. The two general statements we
first aimed at, (G) for all graphs and (D) for all complexes, are false. (The
literature search, made for the general form, found no statement of either.)
So a proof has to use something that paths and cycles have and K_k × K_k lacks.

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

So tr M_Δⁿ ≤ ρⁿ holds for a complex Δ if its faces can be added one at a time,
starting from {∅} (where d = 0), with this at every step and every s ∈ (0, 1]:

> **(L′)** (M(s)ⁿ)_{σσ} ≤ ρ(s)ⁿ·x₀,σ(s)², where σ is the face being added.
> Equivalently, the spectral measure of M(s) at σ, minus its Perron atom,
> has a nonpositive n-th moment.

For n = 1, (L′) is trivial because M_{σσ} = 0. We first conjectured (L′) for
every complex, every face that can be added and every odd n. **That is false**,
in three ways.

1. *A new isolated vertex* (issue #1). Let σ = {v} with v a new vertex. Then b
   is the all-ones vector, which is the ∅ row of M_Δ: b = M_Δ·e_∅. So as s → 0,
   (L′) becomes the ∅ inequality (M_Δⁿ)_{∅∅} ≤ ρⁿx_∅², which fails for
   Ind(C₁₃) and Ind(C₁₄) (§5). At s = 1, (L′) fails for Ind(C₁₄) + v at every
   odd n from 13 to 31 (certified, section 2 of the exact script). A smaller
   example, from issue #1, is Ind(C₆) + v at s = 1/2 and odd n from 23 to 31.
2. *Every order of the faces, for some complexes.* (D) fails for the complexes
   of §5. So however their faces are ordered, (L′) fails at some step.
3. *Small faces next to a long path (proved).* Fix a bound on |σ|. For all
   large N, (L′) fails at n = 13 and small s for every face σ within that
   bound that can be added to Ind(P_N). In particular it fails when
   Ind(P_{N+1}) is built from Ind(P_N): the first new face is an isolated
   vertex.

   *Proof.* Let M = S_{P_N} and m_j = bᵀM^j b. As s → 0, (L′) at n = 13 becomes
   m₁₁ ≤ ρ¹¹(b·u₀)², with u₀ the Perron vector of M. Now
   ρ¹²(b·u₀)² ≤ m₁₂ because 12 is even, and ρ ≥ m₁₃/m₁₂, a Rayleigh quotient.
   So (L′) would give m₁₁·m₁₃ ≤ m₁₂². But m_j counts the independent sets of
   P_{j+1} □ P_N whose first and last layers avoid σ. This is i(P_{j+1} □ P_N) up
   to a factor of at most 4^{|σ|}, and it grows like μ(P_{j+1})^N. Since
   μ(P₁₂)·μ(P₁₄) > μ(P₁₃)² (certified, section 4 of the exact script), it fails
   for large N. ∎

   The relative margin is only 1.8·10⁻¹⁴. For an isolated vertex the failure
   starts, numerically, near N ≈ 10⁷. Tests at small N cannot see it:
   Ind(P₁₂) + v shows nothing.

The floating-point tests in section 6 of
[`scripts/odd_trace_tests.py`](../scripts/odd_trace_tests.py) (odd n ≤ 21) did
not include these cases. They found no violation at the nonempty faces of 403
complexes, including Ind(P₁₂), Ind(C₁₃) and Ind(C₁₄), nor at the added face in
1200 triples (complex, removable maximal face σ, s ∈ [0.05, 1]). In Ind(C₁₄)
itself, (Mⁿ)_{II} ≤ ρⁿx_I² fails at n = 13 at exactly **one** of the 843 faces,
namely I = ∅.

**Where this leaves the proof.** The Lemma still reduces (G) for one H to (L′)
along one order of the faces of Ind(H). For long paths, point 3 rules out the
vertex-by-vertex order. Adding all vertices first and then the faces by size
is not excluded, but we have no proof for any order. The resolvent at σ is
((z − M(s))⁻¹)_{σσ} = 1/(z − s²·G_b(z)), with G_b(z) = bᵀ(z − M_Δ)⁻¹b.
So (L′) is a statement about how this one-step continued fraction transforms
the spectral measure of the vector b, which is the indicator of the induced
subcomplex Δ[V∖σ]. It is not enough to use that σ is addable, i.e. that every
facet τ = σ∖v lies in Δ, so that b ≤ row_τ(M_Δ) entrywise and b contains ∅.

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

  So (D) is preserved under joins with a weighted vertex. For non-uniform
  weights (links that are proper subcomplexes) it is not preserved in general,
  since (D) is false.

**Adversarial tests of (L′)** (script section 7). None of these found a
violation; the worst excess is −10⁻¹⁵ to −10⁻¹³, i.e. ≤ 0 to float precision.
They missed the failures listed in §5b.

* *Small-s limit.* As s → 0, (L′) reduces to
  bᵀM^{m}b ≤ ρ^{m}(b·u₀)² for odd m. The ∅-type failure needs b = e_∅ or
  b = M·e_∅. The first happens for Δ = ∂(simplex), σ = the simplex; tested for
  k = 2…12 vertices, no violation. The second is the new isolated vertex, and
  it fails (§5b).
* *Ind(C_n) plus an edge face {i, i+1}.* This is the only face on the old
  vertices that can be added to Ind(C_n); there b = 1_{Ind(P_{n−2})}. Tested
  for n = 5…16, at s ∈ [10⁻³, 1], for odd n ≤ 39.
* *Grids Ind(3×3), Ind(3×4), Ind(4×4)* plus edge faces.
* *Weighted recursive class 𝒦.* Start from [1] and apply N ↦ Y(N ⊕ −N)Yᵀ
  with arbitrary real weights w ∈ [0, 1]. This class contains all complexes.
  Over 400 random members, (D) holds, and the local inequality holds at
  every live non-root coordinate.

These tests suggested a fully continuous statement:

> **(K)** For every N ∈ 𝒦 and odd n: tr Nⁿ ≤ ρⁿ. Moreover
> (Nⁿ)_{kk} ≤ ρⁿ x_k² at every coordinate except the root.

**Both halves are false.** 𝒦 contains the complexes of §5, for which the trace
half fails, and Ind(C₁₄) + v, for which the local half fails at the coordinate
of v. (By Lemma 5b, the local half at the new coordinates would imply the
trace half for the next level.)

**Dead ends.**

* *FKG.* For bipartite H (which covers P_N), the time chain of the hard-core
  model is antimonotone in the sublattice-flipped order. So every increasing
  f has Cov(f(X₀), f(X_n)) ≤ 0 for odd n. That controls the odd moments
  of increasing vectors, and the sign of the second eigenvalue ("What survives"
  in §5), but no more. The trace would need the identity on 1^⊥ to
  be a positive combination of (centered increasing)⊗(centered increasing),
  and that already fails for P₂: Ind(P₂) is a 3-chain in the flipped order,
  and nested up-sets are positively correlated.
* *Seam decorrelation.* For C_n □ P_N with n odd, the seam constraints are
  decreasing on A-rows and increasing on B-rows. Harris gives
  i(odd) ≤ i(A-seam)·i(B-seam)/i(free). In the additive approximation this
  reduces back to the same inequality, so it is circular.
* *Cylinder superadditivity* λ₀(T_n)λ₀(T_m) ≤ λ₀(T_{n+m}). It is plausible
  for n, m odd but false for n, m even, so it cannot be iterated to the limit.

**Status.** Proved: (G) for P_N (all N) and C_n implies a₂(n) < κ^{n²} for odd n.
Open: (G) for these graphs. False: (K), (D), (G) for every graph, and (L′) for
every face that can be added. The chain (K)/(L′) ⇒ (D) ⇒ (G) therefore starts
from false statements and has to be replaced. The identities above (word
expansion, N ⊕ (−N), resolvent form) stay valid. For long paths the local
inequality fails at small faces even though (G) is expected to hold, so a proof
probably has to work with the whole trace.
For *sufficiently large* odd n, a₂(n) < κ^{n²} is proved by another method that uses
neither (G) nor (D): see [ODD_LARGE_N.md](ODD_LARGE_N.md).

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

**(D_w) is false, because (D) is** (§5; take w = 1). This subsection was written
before that was known. The equivalence below is still correct, but it now links
two false statements. The search did not find a counterexample because its
complexes were too small. The density criterion at the end does not depend on
(D) and is still open.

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

Consequences (each for a fixed odd n; the first two are vacuous wherever (D) fails):

* (D) for all complexes at activity 1 implies (D) at every activity z ∈ [0, 1], with
  w(I) = z^{|I|}.
* The path M(s) of §5b is the case w(σ) = s², w = 1 elsewhere. That w is
  decreasing because σ is maximal. So (D) for all complexes would imply d(s) ≥ 0 along the
  whole path.
* The k×k rows-and-columns families of §5 that are not closed under subsets are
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

No violation, although (D) is false. The searched complexes have at most 110
faces, and the skeleta are a special family. The smallest certified
counterexample in §5 has 4017 faces (k = 8, n = 35), and the closed 3×3 and 4×4
grids are its small members, where the inequality still holds. So this search
says nothing about larger complexes. The small |G| in the last row is not a near miss. It comes from
the full simplex, where M is a tensor power and (D) is proved: the excess
tr Mⁿ/ρⁿ − 1 = (1 − φ^{−2n})^N − 1 tends to −1, while the sum of |r_i|ⁿ grows.
On a simplex the best weight found was always w = 1. That does not carry over
to other complexes, where the optimum can beat that of the largest facet.
All of this is float64 with local ascent.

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

**Done since:** the sign for all *sufficiently large* odd n, which makes E_2
finite. See [ODD_LARGE_N.md](ODD_LARGE_N.md).
