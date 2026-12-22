"""Rigorous sign of a_2(n) - kappa^(n^2) from exact torus counts.

Input: OEIS b-file for A027683 (https://oeis.org/A027683/b027683.txt), and
optionally runs/torus_a2.csv to cross-check our own counts.
Uses only the Chan-Rechnitzer lower/upper bounds on kappa, not our digits,
except for the printed value of eps_n.

  python -I scripts/torus_signs.py b027683.txt [runs/torus_a2.csv]
"""
import re
import sys
from decimal import Decimal as D, getcontext

getcontext().prec = 200
LO = D("1.50304808247533226432206632947555368938578103861030506202810173593385039692344038046329947")
HI = D("1.503048082475332264519")
KAPPA = D("1.50304808247533226432206632947555368938578103861030506202810173593385039692344038046329956")


def val(p, x):
    c = 0
    while x % p == 0:
        x //= p
        c += 1
    return c


a = {}
for line in open(sys.argv[1]):
    if line.strip() and not line.startswith("#"):
        n, v = line.split()
        a[int(n)] = int(v)
N = max(a)

if len(sys.argv) > 2:
    ours = {}
    for line in open(sys.argv[2]):
        m = re.match(r"\s*(\d+)\s*,\s*(\d+)", line)
        if m:
            ours[int(m[1])] = int(m[2])
    common = [n for n in ours if n in a and n > 1]
    assert common and all(ours[n] == a[n] for n in common)
    print(f"our counts agree with the b-file for n = {min(common)}..{max(common)}")

ok = True
for n in range(2, N + 1):
    v = D(a[n])
    sign = "+" if v > HI ** (n * n) else "-" if v < LO ** (n * n) else "?"
    ok &= sign == "+-"[n % 2]
    print(f"{n:3d}  {sign}  eps = {v / KAPPA ** (n * n) - 1:+.3e}")
print("sign is (-1)^n for all n in 2..%d: %s" % (N, ok))

primes = [p for p in range(2, N + 1) if all(p % q for q in range(2, p))]
print("nu_p(a_2(p)-1):", {p: val(p, a[p] - 1) for p in primes})
for p in primes:
    q = p * p
    while q <= N:
        assert (a[q] - a[q // p]) % q == 0
        q *= p
print("congruences a(p^k) = a(p^(k-1)) mod p^k hold for k >= 2")
