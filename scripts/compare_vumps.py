"""Compare VUMPS kappa(chi) with CTMRG kappa(n) and with the reference value.

usage: python -I scripts/compare_vumps.py VUMPS.csv CTMRG.csv [CTMRG2.csv ...]

For each bond dimension present in both, prints the sector split of each run,
log10 |kappa_V - kappa_C|, and log10 (kappa_ref - kappa) for both, where
kappa_ref is KAPPA.txt (175 decimals).
"""
import csv
import math
import os
import sys
from decimal import Decimal, getcontext

getcontext().prec = 260
HERE = os.path.dirname(os.path.abspath(__file__))
REF = Decimal(open(os.path.join(HERE, "..", "KAPPA.txt")).read().strip())


def lg(x):
    x = abs(x)
    return "-inf" if x == 0 else f"{float(x.log10()):8.2f}"


def load(path, key):
    with open(path) as f:
        return {int(r[key]): r for r in csv.DictReader(f)}


def main():
    v = load(sys.argv[1], "chi")
    c = {}
    for p in sys.argv[2:]:
        c.update(load(p, "n"))
    print(f"{'n':>6} {'V(n0,n1)':>11} {'C(n0,n1)':>11} {'log|V-C|':>9} {'log(ref-V)':>10} {'log(ref-C)':>10} {'digitsV':>7}")
    prev = None
    for n in sorted(v):
        kv = Decimal(v[n]["kappa"])
        dv = REF - kv
        dig = int(-float(abs(dv).log10())) if dv != 0 else 175
        mono = "" if prev is None or kv >= prev else "  <-- decrease"
        prev = kv
        if n in c:
            kc = Decimal(c[n]["kappa"])
            print(f"{n:6d} {v[n]['c0'] + ',' + v[n]['c1']:>11} {c[n]['n0'] + ',' + c[n]['n1']:>11} "
                  f"{lg(kv - kc):>9} {lg(dv):>10} {lg(REF - kc):>10} {dig:7d}{mono}")
        else:
            print(f"{n:6d} {v[n]['c0'] + ',' + v[n]['c1']:>11} {'':>11} {'':>9} {lg(dv):>10} {'':>10} {dig:7d}{mono}")


if __name__ == "__main__":
    main()
