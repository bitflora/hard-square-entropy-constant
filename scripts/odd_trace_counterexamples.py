"""Exact counterexamples for docs/ALGEBRAICITY.md §5: (D), (G), (K) and (L') are
false in general. Also certifies, for odd n <= 19, the two inequalities that the
odd-n conjecture needs.

Standard library only. M is the disjointness matrix of a simplicial complex, rho
its spectral radius, x its unit Perron vector. All arithmetic is on integers and
fractions, and every comparison is certified:
  * lo <= rho <= hi are Collatz-Wielandt quotients of a positive integer vector;
  * x_I^2 <= (M^{2K})_II / rho^{2K}, because even powers are sums of squares.

Sections:
  1. (D), (G): the subsets of the rows and columns of a k x k grid. This is
     Ind(H) for H = K_k x K_k (cells adjacent when they differ in row and column)
  2. (L') and the local half of (K): a new isolated vertex next to Ind(C_N)
  3. the defect rho^n - tr M^n can drop when a face is added
  4. mu(P_12) mu(P_14) > mu(P_13)^2, so (L') fails for small faces added to
     Ind(P_N) when N is large
  5. a_2(n) < lambda_0(n)^n and lambda_0(n) < kappa^n for odd n <= 19

Usage: python -I scripts/odd_trace_counterexamples.py [runs/torus_a2.csv]
(under a minute; section 5 needs the csv)
"""
import sys
from fractions import Fraction
from math import comb

KAPPA_LO = Fraction("1.503048082475332264322")  # Chan-Rechnitzer lower bound, cut to 21 decimals


class Complex:
    """Down-closed family of bitmasks with the product v -> M v."""

    def __init__(self, gens):
        fam = {0}
        for g in gens:
            s = g
            while s:
                fam.add(s)
                s = (s - 1) & g
        self.faces = sorted(fam)
        self.at = {f: i for i, f in enumerate(self.faces)}
        self.odd = [i for i, f in enumerate(self.faces) if bin(f).count("1") % 2]
        self.pairs = [[(i, self.at[f ^ (1 << b)]) for i, f in enumerate(self.faces) if f >> b & 1]
                      for b in range(max(fam).bit_length())]

    def mul(self, v):
        """[I & J == 0] = sum over K in I & J of (-1)^|K|: superset sums, signs, subset sums."""
        y = list(v)
        for pr in self.pairs:
            for i, j in pr:
                y[j] += y[i]
        for i in self.odd:
            y[i] = -y[i]
        for pr in self.pairs:
            for i, j in pr:
                y[i] += y[j]
        return y

    def rho(self, steps=60):
        """(lo, hi) with lo <= rho <= hi."""
        v = [1] * len(self.faces)
        for _ in range(steps):
            w = self.mul(v)
            cut = max(0, max(w).bit_length() - 200)
            v = [(a >> cut) + 1 for a in w]
        q = [Fraction(a, b) for a, b in zip(self.mul(v), v)]
        return min(q), max(q)

    def walks(self, face, nmax):
        """[(M^n)_II for n = 0..nmax] at I = face."""
        a = [0] * len(self.faces)
        a[self.at[face]] = 1
        out = [1]
        while len(out) <= nmax:
            b = self.mul(a)
            out += [sum(map(int.__mul__, a, b)), sum(map(int.__mul__, b, b))]
            a = b
        return out[:nmax + 1]


def ind(N, cyclic=False):
    """The faces of Ind(P_N) or Ind(C_N)."""
    return [m for m in range(1 << N) if not m & (m << 1) and not (cyclic and m & 1 and m >> (N - 1))]


def section1():
    print("== 1. (D) and (G) fail: Ind(K_k x K_k) ==")
    for k, nmax in ((7, 41), (8, 41), (9, 17), (10, 13), (12, 9)):
        rows = [sum(1 << (k * i + j) for j in range(k)) for i in range(k)]
        C = Complex(rows + [sum(1 << (k * i + j) for i in range(k)) for j in range(k)])
        # row and column permutations and transposition act transitively on the faces of each size
        tr = [0] * (nmax + 1)
        for a in range(k + 1):
            count = (1, k * k)[a] if a < 2 else 2 * k * comb(k, a)
            tr = [t + count * w for t, w in zip(tr, C.walks((1 << a) - 1, nmax))]
        assert tr[0] == len(C.faces) and tr[1] == 1
        hi = C.rho(40)[1]
        bad = [n for n in range(3, nmax + 1, 2) if tr[n] > hi ** n]
        note = f", excess {float(tr[bad[0]] / hi ** bad[0] - 1):.2e} at n={bad[0]}" if bad else ""
        print(f"  k={k:2d} |F|={len(C.faces):5d}  odd n<={nmax} with tr M^n > rho^n: {bad}{note}")


def section2():
    print("== 2. (L') at s=1, new isolated vertex v: odd n<=31 with (M^n)_vv > rho^n x_v^2 ==")
    K = 40
    for name, N, cyclic in (("C12", 12, True), ("C13", 13, True), ("C14", 14, True), ("P12", 12, False)):
        C = Complex(ind(N, cyclic) + [1 << N])
        lo, hi = C.rho()
        w = C.walks(1 << N, 2 * K)
        bad = [n for n in range(3, 32, 2) if w[n] > hi ** n * w[2 * K] / lo ** (2 * K)]
        print(f"  Ind({name})+v |F|={len(C.faces):4d}  {bad}")


def section3():
    print("== 3. odd n<=25 at which a new isolated vertex lowers the defect rho^n - tr M^n ==")
    for N in (8, 10, 12):
        d = []
        for C in (Complex(ind(N, True)), Complex(ind(N, True) + [1 << N])):
            tr = [sum(c) for c in zip(*(C.walks(f, 25) for f in C.faces))]
            lo, hi = C.rho()
            d.append([(lo ** n - t, hi ** n - t) for n, t in enumerate(tr)])
        print(f"  Ind(C{N}): {[n for n in range(3, 26, 2) if d[1][n][1] < d[0][n][0]]}")


def section4():
    print("== 4. is mu(P_{w-1}) mu(P_{w+1}) > mu(P_w)^2 ? ==")
    mu = {w: Complex(ind(w)).rho() for w in range(8, 17)}
    for w in (9, 11, 13, 15):
        yes = mu[w - 1][0] * mu[w + 1][0] > mu[w][1] ** 2
        assert yes or mu[w - 1][1] * mu[w + 1][1] < mu[w][0] ** 2
        diff = float(mu[w - 1][0] * mu[w + 1][0] / mu[w][1] ** 2 - 1)
        print(f"  w={w:2d}: {'yes' if yes else 'no '}  relative difference {diff:+.2e}")


def section5(path):
    print("== 5. needed for a_2(n) < kappa^(n^2): a_2(n) < lambda_0^n and lambda_0 < kappa^n ==")
    for line in open(path).read().split()[1:]:
        n, a = map(int, line.split(","))
        if n >= 3 and n % 2:
            lo, hi = Complex(ind(n, True)).rho()
            print(f"  n={n:2d}: {a < lo ** n}, {hi < KAPPA_LO ** n}")


if __name__ == "__main__":
    section1()
    section2()
    section3()
    section4()
    if len(sys.argv) > 1:
        section5(sys.argv[1])
