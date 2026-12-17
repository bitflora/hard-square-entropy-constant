"""Compare rotated-lattice CTMRG kappa_R(n) with axis-aligned CTMRG kappa_C(n).

usage: python -I scripts/compare_rot.py ROT.csv CTMRG.csv [CTMRG2.csv ...]

Per n: sector splits, log10 (ref - kappa) for both (ref = KAPPA.txt, 175
decimals), the error law offset log10(ref - kappa) - 4 log10(last kept), and
log10 |kappa_R - kappa_C|. Flags any decrease of kappa_R(n) with n.
"""
import csv
import os
import sys
from decimal import Decimal, getcontext

getcontext().prec = 260
HERE = os.path.dirname(os.path.abspath(__file__))
REF = Decimal(open(os.path.join(HERE, "..", "KAPPA.txt")).read().strip())


def lg(x):
    return "-inf" if x == 0 else f"{float(abs(x).log10()):8.2f}"


def load(path):
    with open(path) as f:
        return {int(r["n"]): r for r in csv.DictReader(f)}


def main():
    r = load(sys.argv[1])
    c = {}
    for p in sys.argv[2:]:
        c.update(load(p))
    print(f"{'n':>6} {'R(n0,n1)':>10} {'C(n0,n1)':>10} {'log(ref-R)':>10} {'log(ref-C)':>10} "
          f"{'offR':>6} {'offC':>6} {'log|R-C|':>9}")
    prev = None
    for n in sorted(r):
        kr = Decimal(r[n]["kappa"])
        er = REF - kr
        offr = float(er.log10()) - 4 * float(r[n]["log10_last_kept"]) if er > 0 else float("nan")
        mono = "" if prev is None or kr >= prev else "  <-- decrease"
        prev = kr
        if n in c:
            kc = Decimal(c[n]["kappa"])
            ec = REF - kc
            offc = float(ec.log10()) - 4 * float(c[n]["log10_last_kept"]) if ec > 0 else float("nan")
            print(f"{n:6d} {r[n]['n0'] + ',' + r[n]['n1']:>10} {c[n]['n0'] + ',' + c[n]['n1']:>10} "
                  f"{lg(er):>10} {lg(ec):>10} {offr:6.2f} {offc:6.2f} {lg(kr - kc):>9}{mono}")
        else:
            print(f"{n:6d} {r[n]['n0'] + ',' + r[n]['n1']:>10} {'':>10} {lg(er):>10} {'':>10} {offr:6.2f}{mono}")


if __name__ == "__main__":
    main()
