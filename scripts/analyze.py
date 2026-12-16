"""Convergence analysis and cost model for the CTMRG runs.

usage: python -I scripts/analyze.py runs/l7_prod.csv [runs/other.csv ...]

* digits vs n, using the largest-n run as reference
* fit of the CTM spectrum  log10 a_n = c0 + c1 ln n + c2 (ln n)^2
* empirical error law  |kappa(n) - kappa| ~ C a_n^4
* extrapolated n, precision, time, RAM and disk for target digit counts
"""
import csv
import math
import sys
from decimal import Decimal, getcontext

import numpy as np

getcontext().prec = 400

CHAN_EST = Decimal("1.50304808247533226432206632947555368938578103861030506202810173593385039692344038046329965")
CHAN_LB = Decimal("1.50304808247533226432206632947555368938578103861030506202810173593385039692344038046329947")


def load(p):
    return [r for r in csv.DictReader(open(p))]


def main(paths):
    # merge runs (later files override earlier ones at equal n); timings are
    # fitted from the LAST file only (the current code)
    byn = {}
    for p in paths:
        for r in load(p):
            byn[int(r["n"])] = r
    rows = [byn[k] for k in sorted(byn)]
    tlast = {int(r["n"]) for r in load(paths[-1])}
    ref = Decimal(rows[-1]["kappa"])
    nref = int(rows[-1]["n"])
    print(f"reference: n={nref} kappa={rows[-1]['kappa']}")
    print(f"ref - Chan estimate = {float(ref - CHAN_EST):.3e} ; ref - Chan lower bound = {float(ref - CHAN_LB):.3e}")
    print()
    print("    n   n0   n1  it  s/iter  log10|k-kref|  4*log10(a_n)  diff")
    ns, lk, err, spi = [], [], [], []
    for r in rows:
        n = int(r["n"])
        k = Decimal(r["kappa"])
        e = abs(k - ref)
        le = float(e.log10()) if e > 0 else float("nan")
        a = float(r["log10_last_kept"])
        s = float(r["secs"]) / max(1, int(r["iters"]))
        if n >= 20:
            print(f"{n:5d} {r['n0']:>4} {r['n1']:>4} {r['iters']:>3} {s:7.2f}  {le:12.2f}  {4*a:12.2f}  {le-4*a:5.2f}")
        ns.append(n); lk.append(a); err.append(le); spi.append(s)
    ns = np.array(ns); lk = np.array(lk); err = np.array(err); spi = np.array(spi)

    m = ns >= 60
    L = np.log(ns[m])
    A = np.vstack([np.ones_like(L), L, L * L]).T
    c, *_ = np.linalg.lstsq(A, lk[m], rcond=None)
    print(f"\nspectrum fit (n>=60): log10 a_n = {c[0]:.3f} {c[1]:+.3f} ln n {c[2]:+.4f} (ln n)^2 ; max resid {np.abs(A@c-lk[m]).max():.3f}")
    A2 = np.vstack([np.ones_like(L), L * L]).T
    c2, *_ = np.linalg.lstsq(A2, lk[m], rcond=None)
    print(f"alt fit           : log10 a_n = {c2[0]:.3f} {c2[1]:+.4f} (ln n)^2 ; max resid {np.abs(A2@c2-lk[m]).max():.3f}")
    ok = m & np.isfinite(err) & (ns < nref * 0.8)
    off = np.median(err[ok] - 4 * lk[ok])
    print(f"error law: log10|kappa(n)-kappa| ~= 4 log10 a_n {off:+.2f}  (median over n<0.8 n_ref)")

    big = np.array([n in tlast for n in ns]) & (ns >= 200)
    p = np.polyfit(np.log(ns[big]), np.log(spi[big]), 1)
    nmax = ns.max()
    t_nmax = float(np.exp(np.polyval(p, math.log(nmax))))
    print(f"time per CTMRG iteration ~ n^{p[0]:.2f} near n={nmax}: {t_nmax:.1f} s (this machine, this code)")

    def n_for(D, quad=True):
        tgt = -(D + 2 + off) / 4.0
        for n in range(20, 10**7):
            l = math.log(n)
            v = c[0] + c[1] * l + c[2] * l * l if quad else c2[0] + c2[1] * l * l
            if v <= tgt:
                return n
        return None

    print("\nTarget  n(quad fit)  n(ln^2 fit)  limbs  est. time (cubic from measured)  RAM      checkpoint")
    for D in [90, 100, 110, 120, 135, 150, 175, 200]:
        n1, n2 = n_for(D), n_for(D, False)
        n = max(n1, n2)
        limbs = math.ceil((D + 25) / 19.27)
        lscale = (limbs / 8) ** 1.6  # measured MpF mul cost ~ L^1.6 in this range
        # cubic extrapolation from largest measured point, and grow 1.2 schedule
        t_iter = t_nmax * (n / nmax) ** 3 * lscale
        total = t_iter * 6 / (1 - 1.2 ** -3)
        bytes_el = 16 + 8 * limbs
        ram = 11 * n * n * bytes_el
        ck = 0.62 * n * n * (9 + 8 * limbs)
        print(f"{D:5d}   {n1:9d}   {n2:9d}   {limbs:5d}   {total/3600:10.1f} h ({t_iter:8.0f} s/iter)   {ram/1e9:6.1f} GB   {ck/1e9:6.2f} GB")


if __name__ == "__main__":
    main(sys.argv[1:] or ["runs/l7_prod.csv"])
