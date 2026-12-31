"""Pair the rotated (R) and axis (C) CTMRG sequences at equal n.

Empirically kappa - kappa_C(n) ~= 2 (kappa - kappa_R(n)) (see docs/RESULTS.md 3d), so
E(n) = 2 kappa_R - kappa_C cancels the leading truncation error. Prints, per n,
log10(ref - C), log10|ref - E| and the ratio (kappa_R - kappa_C)/(ref - kappa_C).

When C reaches or exceeds the finite reference, its log difference and the
ratio based on that difference are marked n/a. A zero extrapolation error
is printed as -inf in the log column and 0 in the sign column.

usage: python -I scripts/rot_extrap.py ROT.csv CTMRG.csv [CTMRG2.csv ...]
"""
import csv, os, sys
from decimal import Decimal as D, getcontext
getcontext().prec = 260
HERE = os.path.dirname(os.path.abspath(__file__))
REF = D(open(os.path.join(HERE, "..", "KAPPA.txt")).read().strip())
r = {int(x["n"]): x for x in csv.DictReader(open(sys.argv[1]))}
c = {}
for p in sys.argv[2:]:
    c.update({int(x["n"]): x for x in csv.DictReader(open(p))})
print(f"{'n':>6} {'log(ref-C)':>10} {'log|ref-E|':>10} {'sign':>4} {'ratio':>8}")
for n in sorted(set(r) & set(c)):
    kr, kc = D(r[n]["kappa"]), D(c[n]["kappa"])
    e = 2 * kr - kc
    dc, de = REF - kc, REF - e
    log_c = f"{dc.log10():.2f}" if dc > 0 else "n/a"
    ratio = f"{(kr - kc) / dc:.5f}" if dc > 0 else "n/a"
    log_e = f"{abs(de).log10():.2f}" if de else "-inf"
    sign = "+" if de > 0 else "-" if de < 0 else "0"
    print(f"{n:6d} {log_c:>10} {log_e:>10} {sign:>4} {ratio:>8}")
