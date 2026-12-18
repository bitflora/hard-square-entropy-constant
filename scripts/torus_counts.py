"""Exact independent-set counts a_2(n) of the n x n torus (Z/nZ)^2.

a_2(n) = tr(T_n^n), T_n the 0/1 transfer matrix between independent sets of
the n-cycle (rows I, J compatible iff I & J == 0). Conventions follow Svoray
(arXiv:2608.28332): a_2(1) = 2 (edgeless single vertex), and for n = 2 the
torus is the 4-cycle (single edges, not doubled).

The trace is computed modulo several ~20-bit primes with float64 BLAS
matmuls (exact while L * p^2 < 2^53) and recombined by CRT.

Usage: python -I scripts/torus_counts.py NMAX [out.csv]
"""
import sys
import time

import numpy as np


def cycle_states(n):
    if n == 1:
        return [0]
    full = (1 << n) - 1
    out = []
    for m in range(1 << n):
        rot = ((m << 1) | (m >> (n - 1))) & full
        if m & rot == 0:
            out.append(m)
    return out


def primes_below(start, count, L):
    ps = []
    p = start
    while len(ps) < count:
        p -= 1
        if p < 3:
            raise ValueError
        if all(p % q for q in range(2, int(p ** 0.5) + 1)):
            ps.append(p)
    return ps


def matmul_mod(A, B, p):
    C = A @ B
    return np.fmod(C, p)


def trace_power_mod(T, n, p):
    """tr(T^n) mod p, with T a float64 0/1 matrix."""
    a, b = n // 2, n - n // 2  # tr(T^n) = sum(T^a * (T^b)^T)

    def power(k):
        R = None
        X = T.copy()
        while k:
            if k & 1:
                R = X.copy() if R is None else matmul_mod(R, X, p)
            k >>= 1
            if k:
                X = matmul_mod(X, X, p)
        return R

    Pa = power(a)
    Pb = Pa if b == a else matmul_mod(Pa, T, p)
    # elementwise products < p^2, sum over L^2 terms: do it in exact integers
    s = 0
    for i in range(Pa.shape[0]):
        s += int(np.dot(Pa[i].astype(np.int64), Pb[:, i].astype(np.int64)) % p)
    return s % p


def a2(n):
    if n == 1:
        return 2
    st = cycle_states(n)
    L = len(st)
    arr = np.array(st, dtype=np.int64)
    T = ((arr[:, None] & arr[None, :]) == 0).astype(np.float64)
    if L <= 64:  # small: exact integer arithmetic
        M = [[int(x) for x in row] for row in T]
        P = [[int(i == j) for j in range(L)] for i in range(L)]
        for _ in range(n):
            P = [[sum(P[i][k] * M[k][j] for k in range(L)) for j in range(L)] for i in range(L)]
        return sum(P[i][i] for i in range(L))
    pmax = int((2 ** 53 / L) ** 0.5)
    pmax = min(pmax, 2 ** 26)
    bits_needed = 0.59 * n * n + 2 * n + 64  # a_2(n) <= 3^{n^2/2}·... generous
    import math
    nprimes = int(bits_needed / math.log2(pmax - 1000)) + 2
    ps = primes_below(pmax, nprimes, L)
    res, mod = 0, 1
    for p in ps:
        r = trace_power_mod(T, n, p)
        # CRT
        t = ((r - res) * pow(mod, -1, p)) % p
        res += mod * t
        mod *= p
    return res


if __name__ == "__main__":
    nmax = int(sys.argv[1])
    out = sys.argv[2] if len(sys.argv) > 2 else None
    rows = []
    for n in range(1, nmax + 1):
        t0 = time.time()
        v = a2(n)
        rows.append((n, v))
        print(f"{n} {v}  ({time.time() - t0:.1f}s)", flush=True)
        if out:
            with open(out, "w") as f:
                f.write("n,a2\n")
                for nn, vv in rows:
                    f.write(f"{nn},{vv}\n")
