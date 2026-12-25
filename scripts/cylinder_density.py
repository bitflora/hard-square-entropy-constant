"""Hard squares on the cylinder C_n x Z at activity z: parity ordering of the
density (docs/ALGEBRAICITY.md section 5d).

p_n(z) = log lambda_0(n, z) / n and the density rho_n(z) = z p_n'(z), from the top
eigenpair of the periodic transfer matrix (float64 Lanczos).

Usage: python scripts/cylinder_density.py [--nmax 16] [--procs 8]
"""
import os

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"

import argparse
from multiprocessing import Pool

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh

ZS = [0.05, 0.2, 0.5, 0.75, 1, 1.5, 2, 2.5, 3, 3.5, 3.79, 5, 8]
TOL = 1e-13


def top(a):
    n, z = a
    S = np.array([m for m in range(1 << n) if m & ((m >> 1) | ((m & 1) << (n - 1))) == 0])
    c = np.array([bin(s).count("1") for s in S], float)
    d = z ** (c / 2)

    def mv(x):
        y = np.zeros(1 << n)
        y[S] = d * x.ravel()
        y = y.reshape((2,) * n)
        for ax in range(n):             # sum over configurations disjoint from the row
            y0, y1 = np.take(y, 0, ax), np.take(y, 1, ax)
            y = np.stack([y0 + y1, y0], ax)
        return d * y.reshape(-1)[S]

    w, v = eigsh(LinearOperator((len(S),) * 2, matvec=mv, dtype=float), k=1, which="LA",
                 tol=1e-14, v0=np.ones(len(S)))
    return a, float(np.log(w[0]) / n), float((c * v[:, 0] ** 2).sum() / n)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nmax", type=int, default=16)
    ap.add_argument("--procs", type=int, default=8)
    o = ap.parse_args()
    jobs = [(n, z) for n in range(o.nmax, 2, -1) for z in ZS]
    with Pool(o.procs) as pool:
        res = {a: (r, p) for a, p, r in pool.imap_unordered(top, jobs)}
    odd, even = range(3, o.nmax + 1, 2), range(4, o.nmax + 1, 2)
    for q, name in enumerate(("density rho_n(z)", "pressure p_n(z)")):
        print(f"== {name}, 3 <= n <= {o.nmax} (comparisons to {TOL:g}) ==")
        print("     z  odd incr  even decr  odd<even  largest odd n     largest even n")
        for z in ZS:
            a = [res[n, z][q] for n in odd]
            b = [res[n, z][q] for n in even]
            up = all(y > x - TOL for x, y in zip(a, a[1:]))
            dn = all(y < x + TOL for x, y in zip(b, b[1:]))
            print(f"  {z:4g}  {up!s:8s}  {dn!s:9s}  {max(a) < min(b) + TOL!s:8s}  "
                  f"{a[-1]:.12f}    {b[-1]:.12f}")


if __name__ == "__main__":
    main()
