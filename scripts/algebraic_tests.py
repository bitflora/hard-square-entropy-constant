"""Numerical tests bearing on the algebraicity of kappa (Svoray, arXiv:2608.28332).

1. Torus counts vs kappa^{n^2}: eps_n = a_2(n)/kappa^{n^2} - 1 (sign and size),
   so n in E_2 = {n : a_2(n) = kappa^{n^2}} can be excluded n by n.
2. Integer powers: distance of kappa^m to the nearest integer, for every m the
   precision resolves. n in E_2 forces kappa^{n^2} to be an integer, and also
   kappa^D for D = deg kappa (docs/ALGEBRAICITY.md section 3).
3. Congruence sanity checks on the counts (Svoray Thm 3.4, Prop 3.25) and the
   p-adic tameness data nu_p(a_2(p) - 1) used in his Section 5.
4. LLL exclusion: for each degree D, a lower bound H_D such that kappa is not a
   root of any nonzero integer polynomial of degree <= D with all coefficients
   of absolute value < H_D. The bound is H >= lambda_1 / sqrt(D+1+E^2), with
   lambda_1 >= min_i |b_i*| (Gram-Schmidt of the reduced basis; valid for any
   basis) and E the accumulated rounding/precision error of the last column.

Assumes kappa (KAPPA.txt) is correct to DELTA (default 1e-172, three digits
below the 175 decimals claimed). Usage:
  python -I scripts/algebraic_tests.py KAPPA.txt runs/torus_a2.csv [DMAX]
"""
import math
import sys
from fractions import Fraction

from flint import fmpz_mat

DIGITS_TRUST = 172


def load_kappa(path):
    s = open(path).read().split()[0].strip()
    ip, fp = s.split(".")
    return int(ip + fp), len(fp)  # kappa ~ K / 10^f


def nu(p, x):
    if x == 0:
        return math.inf
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def main():
    K, f = load_kappa(sys.argv[1])
    counts = {}
    for line in open(sys.argv[2]).read().split()[1:]:
        n, a = line.split(",")
        counts[int(n)] = int(a)
    dmax = int(sys.argv[3]) if len(sys.argv) > 3 else 40
    kap = Fraction(K, 10 ** f)
    delta = Fraction(1, 10 ** DIGITS_TRUST)
    kmax = kap + delta
    log10k = math.log10(float(kap))

    print("== 1. torus counts vs kappa^(n^2) ==")
    print(" n   log10 a_2(n)   eps_n = a_2(n)/kappa^(n^2) - 1   sign")
    for n in sorted(counts):
        a = counts[n]
        N = n * n
        # a / kappa^N - 1 = (a*10^(fN) - K^N) / K^N ; rel. error of kappa^N <= N*delta/kappa
        num = a * 10 ** (f * N) - K ** N
        eps = Fraction(num, K ** N)
        err = N * delta / kap * 2
        sure = abs(eps) > err
        e = float(eps) if abs(eps) > Fraction(1, 10 ** 300) else 0.0
        print(f"{n:2d}  {math.log10(a):12.3f}   {e: .6e}   {'+' if eps > 0 else '-'}{'' if sure else ' (unresolved)'}")

    print("\n== 2. distance of kappa^m to the nearest integer ==")
    # Fixed-point enclosure [lo, hi] / S of kappa^m, rounded outwards.
    S, T, e = 10 ** 400, 10 ** f, 10 ** (f - DIGITS_TRUST)
    lo = hi = S
    worst = None
    mlimit = 0
    while True:
        lo = lo * (K - e) // T
        hi = -(-hi * (K + e) // T)
        if hi // S * S >= lo:  # the enclosure contains an integer
            break
        mlimit += 1
        d = min(lo % S, S - hi % S)
        if worst is None or d < worst[1]:
            worst = (mlimit, d)
    m, d = worst
    print(f"kappa^m is not an integer for 1 <= m <= {mlimit} (enclosures; m = {mlimit + 1} is unresolved).")
    print(f"min over m of dist(kappa^m, Z) = {float(Fraction(d, S)):.3e} at m = {m}")
    print(f"=> if E_2 is nonempty, deg kappa >= {mlimit + 1}, because kappa^(deg kappa) is then an integer.")
    sq = [n for n in range(1, 200) if n * n <= mlimit]
    print(f"=> kappa^(n^2) is not an integer for n <= {sq[-1]}, so E_2 has no element <= {sq[-1]}.")

    print("\n== 3. congruence checks and tameness data ==")
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        if p in counts:
            a = counts[p]
            print(f"p={p:2d}: a_2(p) mod p = {a % p}, nu_p(a_2(p)-1) = {nu(p, a - 1)}"
                  f"{'  (tame by Prop 3.19(1))' if nu(p, a - 1) == 1 else ''}")
    for p in (2, 3, 5):
        k = 2
        while p ** k in counts:
            ok = (counts[p ** k] - counts[p ** (k - 1)]) % (p ** k) == 0
            print(f"a_2({p}^{k}) == a_2({p}^{k - 1}) mod {p}^{k}: {ok}; nu_p(a-1) = {nu(p, counts[p ** k] - 1)}")
            k += 1
    if 5 in counts:
        print(f"Prop 3.25 (d=2): a_2(5) mod 25 = {counts[5] % 25} (predicted {(1 + 5 * (2 + 4)) % 25})")

    print("\n== 4. LLL exclusion of low-degree algebraic kappa ==")
    print(" D   min|b_i*|-bound on naive height H   log10 H   D*log10 H   shortest vector's max|coef|")
    for D in range(1, dmax + 1):
        # scale so that C * D * kmax^D * delta ~ 1
        C = int(Fraction(1) / (delta * D * kmax ** D))
        cols = []
        e_tot = Fraction(0)
        for i in range(D + 1):
            ki = kap ** i
            ci = round(C * ki)
            cols.append(ci)
            e_tot += C * i * kmax ** max(i - 1, 0) * delta + Fraction(1, 2)
        rows = []
        for i in range(D + 1):
            r = [0] * (D + 2)
            r[i] = 1
            r[D + 1] = cols[i]
            rows.append(r)
        B = fmpz_mat(rows).lll()
        # Gram-Schmidt norms via leading Gram minors
        Bl = B.tolist()
        G = fmpz_mat([[sum(int(x) * int(y) for x, y in zip(Bl[i], Bl[j])) for j in range(D + 1)]
                      for i in range(D + 1)])
        dets = [1]
        for k in range(1, D + 2):
            sub = fmpz_mat([[G[i, j] for j in range(k)] for i in range(k)])
            dets.append(int(sub.det()))
        gs2 = [Fraction(dets[k + 1], dets[k]) for k in range(D + 1)]
        lam1_sq = min(gs2)
        Hsq = lam1_sq / (D + 1 + e_tot ** 2)
        log10H = 0.5 * (math.log10(Hsq.numerator) - math.log10(Hsq.denominator))
        b1 = [int(x) for x in Bl[0][: D + 1]]
        # If E_2 is nonempty, kappa is a root of x^(n^2) - a_2(n): all conjugates
        # have modulus kappa, so the minimal polynomial (monic, degree D) has
        # |coef_j| <= binom(D, j) kappa^j. Compare with the LLL lower bound.
        cap = max(math.comb(D, j) * float(kmax) ** j for j in range(D + 1))
        flag = "  E_2 nonempty impossible" if math.log10(cap) < log10H else ""
        print(f"{D:2d}   H >= 10^{log10H:7.2f}   {log10H:7.2f}   {D * log10H:7.1f}   "
              f"10^{math.log10(max(abs(c) for c in b1)):.1f}   cap 10^{math.log10(cap):.1f}{flag}")


if __name__ == "__main__":
    main()
