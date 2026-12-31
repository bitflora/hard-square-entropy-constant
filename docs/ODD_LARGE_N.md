# a_2(n) < κ^{n²} for all sufficiently large odd n

Date: 2026-12-24. Status: complete proof, computer-assisted at two constants
(§5). n₀ is not explicit.

> **Theorem.** There is n₀ such that a_2(n) < κ^{n²} for every odd n ≥ n₀.

With the even case (ALGEBRAICITY.md §1), **Svoray's exceptional set
E_2 = {n : a_2(n) = κ^{n²}} is finite**, and it contains only odd n with
33 ≤ n < n₀. So his Thm 4.15(2) applies for all large n: if κ is algebraic, then
deg a_2(n)^{1/n²} → ∞ along all n, not only along even n. The theorem does not
use the trace inequalities (G) and (D) of ALGEBRAICITY.md §5 ((D) is false in general),
and it does not say whether κ is algebraic.

**Idea.** Let G = C_n □ C_n and let B = G × K₂ be its bipartite double cover.
Then i(G)² = i(B)·(1 − Q), where Q is the probability that a "disagreement set"
contains an odd cycle. Write i(B) = κ^{2n²}(1 + E). We show liminf Q^{1/n} ≥ R_f and
|E| ≤ C n² θⁿ, with R_f > 0.4658 and θ < 0.4548. So Q > E for large n.

Notation: z is the activity (z = 1 unless stated), p = occupation probability,
n is odd, |x| = x₁ + x₂ for x ∈ Z².

## 1. The double-cover identity

For a finite graph G, an independent set of G × K₂ is a pair (A, A′) of
vertex sets with no edge of G between A and A′. Put W = A △ A′.

**Lemma 1.** i(G)² = i(G × K₂)·P(G[W] is bipartite), for (A, A′) uniform on
Ind(G × K₂).

*Proof.* Fix S = A ∩ A′ and W. S must be independent, with no edges to W. Given
that, (A, A′) is valid iff each component of G[W] lies entirely in A or entirely
in A′: 2^{c(W)} choices. Now count pairs (I, J) of independent sets of G with
I ∩ J = S and I △ J = W. The conditions on S are the same, and each component of
G[W] must be properly 2-coloured by (I, J): 2^{c(W)} choices if G[W] is
bipartite, otherwise none. ∎

(This is the counting behind Zhao's i(G)² ≤ i(G × K₂).)

**Lemma 2 (van den Berg–Steif 1994, Thm 2.4).** Let H be a finite bipartite graph, σ, σ′ independent hard-core
samples on H. Then P(u ↔ v in σ △ σ′) = 2·|Cov(σ_u, σ_v)|, and the covariance has
sign (−1)^{dist(u,v)} (or is 0).

*Proof.* Given S and W, each component of W carries an independent fair choice
of its two proper colourings. With d = σ − σ′, E[d_u d_v] = (−1)^{dist}·P(u ↔ v),
and E[d_u d_v] = 2 Cov(σ_u, σ_v). ∎

For G = C_n □ C_n, n odd: B = Z²/Λ with Λ = {(an, bn) : a + b even}, via
x ↦ (x mod n, |x| mod 2). B is a 4-regular bipartite torus with 2n² vertices.
Define E and Q by i(B) = κ^{2n²}(1 + E), Q = P_B(G[W] has an odd cycle). Then

  a_2(n)² = κ^{2n²}(1 + E)(1 − Q),  so **a_2(n) < κ^{n²} if E < Q.**

## 2. Upper bound for E: a tilted tree contraction

Weitz (2006): p_v(G) equals the root occupation probability on the tree
T(G, v) of self-avoiding walks from v. A walk that closes a cycle ends in a
pinned leaf, occupied or empty according to a fixed order on the edges at
the closing vertex. On quotients of Z² we order edges by direction, so the pinning
depends only on step directions.

For a tree vertex u let R_u = z ∏(1 + R_i)^{-1} over its unpinned children
(R_u = 0 if a child is pinned occupied), and p = R/(1 + R). Fix β = 0.57 and use
the coordinate dξ = p^β d log R = R^{β−1}(1+R)^{−β} dR. It is bounded: ξ ≤ 1/β for
0 ≤ R ≤ 1. From d log R_u = −Σ p_i d log R_i,

  ∂ξ_u/∂ξ_i = −p_u^β p_i^{1−β}.  (1)

**Contraction (certified, §5).** Let p_i ∈ [0, ½] for three children,
q = ∏(1 − p_i), p_u = q/(1+q), T = 0.394, h = 0.75. Then

* (a) p_u^β Σ p_i^{1−β} ≤ ρ₀ = 0.84;
* (b) p_u^β Σ a_i p_i^{1−β} ≤ 1 for a = (e^T, e^T, h e^{−T}) and for
  a = (e^{−T}, e^{−T}, e^T/h).

Missing children are p_i = 0. For z < 1 the same bounds hold, since p_u = zq/(1+zq)
is smaller and the p_i-range shrinks.

(b) says the following. Tilt a walk by e^{T(x₁+x₂)}, and give last step +e₁ or
+e₂ the weight 1 and last step −e₁ or −e₂ the weight h. A nonbacktracking walk has
three continuations: after a + step two are + and one is −, and after a − step the
reverse. So each step contracts with constant ≤ 1. By induction up the tree, for
every non-root u and every antichain D below u,

  Σ_{w∈D} ∏_{u→w}(p_u^β p_i^{1−β})·e^{T·|x_w − x_u|} ≤ 1/h,  (2)

where every tree vertex may use its own values p. The four reflected tilts
(±T, ±T) work equally. A root u (four children) costs only a constant factor.

**Proposition 3.** |E| ≤ C n² θⁿ for large n, with θ = e^{−2T} = 0.454753….

*Proof.* Let B_M = Z²/(2MZ)². Compare the trees of B and B_M at activity z ≤ 1,
both read as walks x₀, x₁, … in Z².

1. A walk that closes in Z² itself closes in both trees, with the same pinning.
   So the trees agree until a vertex w = (x₀…x_k) that has a child x_{k+1} with
   x_{k+1} − x_i = ω for some i ≤ k and some ω ≠ 0 in Λ ∪ 2MZ². Let D be the
   antichain of first such w.
2. At w ∈ D, |Δξ_w| ≤ 1/β. Above D the recursions are identical, so by (1) and the
   mean value theorem |Δξ_root| ≤ (1/β) Σ_{w∈D} ∏ p_u^β p_i^{1−β}, for some
   admissible values p at each vertex.
3. Split each walk at u = (x₀…x_i). By (a), Σ_u ∏(root→u) ≤ C Σ_k ρ₀^k < ∞.
   After u the displacement is ω minus one unit step. For ω = (an, bn) use the
   tilt with the signs of a, b. By (2) the sum over w is
   ≤ C e^{−Tn(|a|+|b|)}. Nonzero ω ∈ Λ has |a| + |b| ≥ 2, so summing over ω gives
   ≤ C θⁿ. Vectors of 2MZ² contribute ≤ C e^{−2TM}.
4. At the root dp = −(1−p) p Σ p_i^{1−β} dξ_i, and p ≤ z. So
   |p_B(z) − p_{B_M}(z)| ≤ C z (θⁿ + e^{−2TM}).
5. z·d/dz log i(·; z) = (number of vertices)·p. Integrate over z ∈ (0, 1] and let
   M → ∞. Since log i(B_M)/|B_M| → log κ, |log i(B)/(2n²) − log κ| ≤ Cθⁿ. ∎

By (a) alone the same tree gives strong spatial mixing on Z² and all its
quotients: influences decay like C ρ₀^{dist}, uniformly in boundary conditions.
(This is Weitz's theorem at z = 1 < 27/16.) Hence there is a unique plane Gibbs
measure μ, local laws on large tori converge to it, and far-apart windows become
independent.

## 3. Lower bound for Q: FKG gluing

Let c(x) = Cov_μ(σ₀, σ_x). By Lemma 2 (on large tori), |c(x)| = (−1)^{|x|}c(x).

**Proposition 4.** For every ℓ ≥ 1, liminf_{n odd} Q^{1/n} ≥ |c(ℓ, 0)|^{1/ℓ}.

*Proof.* The hard-core measure on the bipartite graph B satisfies the FKG lattice
condition when layer 0 is ordered upwards and layer 1 downwards. "v ∈ A∖A′" means
(v,0) occupied and (v,1) empty, which is increasing. So "u ↔ v inside A∖A′ within a
given ball" is increasing.

Take u_j = (jℓ, 0), j = 0…m−1, and u_m = u₀, the last gap ℓ′ = n − (m−1)ℓ in
[ℓ, 2ℓ). Let F_j = {u_j ↔ u_{j+1} in A∖A′ within the ball of radius r about u_j},
with r ≥ 2ℓ fixed and n > 2r + 1. The radius-r ball in ℤ² projects isomorphically
onto the induced ball in G. Two points in the ball have distance at most 2r, while
an extra edge modulo n would require distance at least n − 1. Thus the paths lift
with displacements (ℓ, 0) and, for the last gap, (ℓ′, 0). On ∩F_j their concatenation
is a closed walk in A∖A′ whose lift goes from 0 to (n, 0). Its length has the parity
of n, so it is odd, and G[W] has an odd cycle. By FKG,
Q ≥ ∏ P(F_j).

As n → ∞ with r fixed, a ball in G lifts to two far-apart balls in B, so
(A, A′) on the ball converges to two independent samples σ, σ′ of μ, with A = σ
on even sites and A = σ′ on odd sites (A′ the other way). So
P(F_j) → P(0 ↔ (ℓ,0) in σ△σ′ within the ball, σ₀ = 1). By colour symmetry
and Lemma 2 on tori, this is at least |c(ℓ,0)| − ε_r, where
ε_r = Σ_{dist(y,0)=r} |c(y)| → 0. The last factor has a positive limit for each of
the ℓ possible values of ℓ′. Take n → ∞, then r → ∞. ∎

## 4. From one site to a transfer-operator ratio

Under μ the columns form a stationary reversible Markov chain (Gibbs property,
uniqueness, reflection). Let K be its self-adjoint transition operator. For a
finite window and a_y ≥ 0 put f = Σ_y a_y (−1)^y (σ_{(0,y)} − E σ).

**Proposition 5.** lim_j |c(2j, 0)|^{1/(2j)} ≥ R_f := |⟨f, Kf⟩| / ⟨f, f⟩.

*Proof.* K^{2j} ≥ 0, so by Cauchy–Schwarz and translation invariance
|c(2j, y)| ≤ c(2j, 0), and ⟨f, K^{2j}f⟩ ≤ (Σa_y)² c(2j, 0). By Jensen for the
spectral measure of f, ⟨f, K^{2j}f⟩ ≥ ⟨f,f⟩ R_f^{2j}. ∎

Since the signs of c are known,
R_f = Σ a_y a_{y′}|c(1, y−y′)| / Σ a_y a_{y′}|c(0, y−y′)|.

**Conclusion.** Propositions 4 and 5 give Q ≥ (R_f − ε)ⁿ for large odd n, and
Proposition 3 gives E ≤ Cn²θⁿ. If R_f > θ then E < Q for large n, which proves the
theorem. ∎

## 5. The two certified constants

Run `python3 scripts/odd_large_n_exact.py` (standard library only; output in
[`runs/odd_large_n_exact.txt`](../runs/odd_large_n_exact.txt)). The strict
inequalities below use rational arithmetic. In particular, the proof only needs
**one** choice of f in §4.

### The contraction

Write P(p) = q/(1+q), r = 1−β. Take b_i ≥ a_i for the three weights in §2.
To enclose e^T, sum its Taylor series through degree 8. The omitted tail lies
between 0 and (T⁹/9!)/(1−T/10), by the ratio of consecutive terms. The lower
sum alone gives θ = e^{−2T} < 0.4548.

For each triple the script supplies a positive point x in the cube and rational
upper bounds y_i ≥ x_i^r and C ≥ P(x)^β, verified by taking 100th powers.
Set w_i = b_i y_i and S = Σ w_i. By concavity,

    a_i p_i^r ≤ w_i (1 + r (p_i − x_i)/x_i).

The bracket is nonnegative even at p_i = 0. Sum and use 1+u ≤ exp(u).
Also log P is concave, since s − log(1+exp(s)) is increasing and concave in
s = Σ log(1−p_i), itself concave. Its tangent at x therefore gives

    P(p)^β Σ a_i p_i^r ≤ C S exp(Σ g_i (p_i − x_i)),
    g_i = r w_i/(S x_i) − β/((1+q(x))(1−x_i)).

The exponent is at most Δ = Σ max(−g_i x_i, g_i (½−x_i)). The script checks
0 ≤ Δ < 1 and C S < (1−Δ) times the required bound (1 for each tilt, 0.84
without tilt). This suffices since exp(Δ) ≤ 1/(1−Δ).

### A finite witness for R_f

Use the 25 weights v_i = min(i+1, 25−i, 10) for 0 ≤ i < 25. Write
D_j(d) = |c(j,d)| / Var_μ(σ₀). By exchange of axes and the covariance signs,
D_j(d) is the difference of the probabilities of an increasing event at (d,j)
given σ₀ = 1 and given σ₀ = 0, in that order. The event is occupation on
even sites and vacancy on odd sites. This uses the identity
Cov(X,Y) = Var(X) (E[Y|X=1] − E[Y|X=0]) for a nonconstant binary X.

Let p(s,t,d,j) be that event's probability in [−33,33] × [−10,10] with
σ₀ = t and every exterior site of parity s occupied, the others vacant.
In the flipped order s = 0 is the upper boundary and s = 1 the lower.
With the pin fixed the hard-core constraints still satisfy the FKG lattice
condition. Condition on the exterior and then average. Monotonicity in
the boundary gives

    L(d) = max(0, p(1,1,d,1) − p(0,0,d,1)) ≤ D₁(d),
    U(d) = p(0,1,d,0) − p(1,0,d,0) ≥ D₀(d).

Group ordered pairs of indices by d = |i−i′|. Their weight A(d) is
Σ_i v_i v_{i+d} over valid indices, doubled for d > 0. The script checks

    R_f ≥ Σ A(d) L(d) / Σ A(d) U(d) > 4658/10000 > θ.

To count configurations, a column mask has no adjacent occupied sites.
Boundary sites of parity different from s are forced empty. Adjacent columns
must be disjoint. For incoming counts V(S), form G(U) = Σ_{S ⊇ U} V(S).
Then the count at mask T is Σ_{U ⊆ T} (−1)^|U| G(U) by inclusion-exclusion.
Both sums can be done one bit at a time since every submask is valid.
Reflect the right counts to start the left counts at column zero, apply the
pin there and propagate to the right. At a given column, multiplying the
two counts for the same mask counts each configuration once (activity 1).

The older floating-point runs for [the tilt](../runs/odd_large_n_tilt.txt)
and [a different, 14-site cosine window](../runs/odd_large_n_cov.txt) remain
numerical cross-checks. The exact argument uses neither their rounding
margins nor the cosine-window estimate.

**Sanity checks** (`scripts/odd_large_n_check.py`, `runs/odd_large_n_check.txt`):

| n | i(B) | E | Q |
|---|---|---|---|
| 3 | 1650 | 7.64e-02 | 2.99e-01 |
| 5 | 713521833 | 1.10e-02 | 8.65e-02 |
| 7 | 2.208e17 | 1.54e-03 | 2.29e-02 |
| 9 | 4.674e28 | 2.10e-04 | 5.87e-03 |

Lemma 1, and the double-cover analogue of Lemma 2, were also checked by brute force
on 25 random graphs and the 3 × 3 torus (`scripts/odd_large_n_ident.py`). The tree with direction pinning reproduces
the exact occupation probability on B for n = 3 at z = 0.2, 0.5, 1 to 10⁻¹⁶.

## 6. What is left

* **All odd n.** This would need an explicit n₀ ≤ 33. The constants here are far
  too lossy: even the bare ratio (0.479/0.4548)ⁿ does not beat n² until n is in the
  hundreds. One would need a sharper bound on E (its true rate is about 0.37, not
  0.45) and an explicit lower bound on Q.
* **The trace inequality (G)** for paths and cycles is still open and would settle every
  odd n. It is not needed for the finiteness of E_2. The general forms, (G) for all
  graphs and (D) for all complexes, are false (ALGEBRAICITY.md §5).
* **Literature** (checked 2026-12-24). Known ingredients: the counting in Lemma 1
  (Zhao, CPC 19 (2010) 315–320); Lemma 2 and the FKG order (van den Berg–Steif,
  SPA 49 (1994) 179–197, Thm 2.4 and eq. (3.1)); the self-avoiding-walk tree (Weitz,
  STOC 2006, 140–149). A brief web search found no earlier use of the
  combination or of the theorem. MathSciNet was not searched.
* **Paper.** The proof and exact checks are in §4 of `paper/hard_squares.tex`.
