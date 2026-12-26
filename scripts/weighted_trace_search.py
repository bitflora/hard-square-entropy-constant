"""Directed counterexample search for (D), docs/ALGEBRAICITY.md section 5d.

(D): tr M^n <= rho(M)^n, n odd, for the disjointness matrix M of a simplicial
complex. Section 5d proves that (D) for all complexes is equivalent (n >= 3) to
    tr M_w^n <= rho(M_w)^n,   M_w = W^(1/2) M W^(1/2),
for all face weights w that decrease under inclusion. Here we maximise
    G = sum_{i>=1} r_i^n / sum_{i>=1} |r_i|^n,   r_i = mu_i / rho,
over w. G > 0 would be a counterexample. G lies in [-1, 1].

(D) is false: odd_trace_counterexamples.py has exact counterexamples, the smallest
with 4017 faces. The complexes searched here are too small to show that.

  1. reduction: genuine complexes with m junk vertices per layer converge to M_w
  2. gradient ascent over w on simplices, grid complexes and the Fano plane
  3. the same on random complexes (fixed seeds and run counts)
  4. skeleta of the simplex, by S_N-isotypic blocks, w = 1

Usage: python scripts/weighted_trace_search.py [--quick] [--procs 8]
About a minute with 8 processes.
"""
import os

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"

import argparse
from math import lgamma
from multiprocessing import Pool

import numpy as np


def downclose(gens):
    out = set()
    for g in gens:
        s = g
        while True:
            out.add(s)
            if s == 0:
                break
            s = (s - 1) & g
    return np.array(sorted(out))


def disj(F):
    return ((F[:, None] & F[None, :]) == 0).astype(float)


def excess(A, n):
    w = np.linalg.eigvalsh(A)
    return float(np.sum((w[:-1] / w[-1]) ** n))


def ascend(F, n, rng, steps):
    """Adam ascent on G. Weights log w(I) = max_{J >= I} v(J) are decreasing."""
    M = disj(F)
    sup = (F[:, None] & F[None, :]) == F[:, None]
    v = rng.normal(0, rng.choice([0.3, 1, 3]), len(F))
    m, s = np.zeros_like(v), np.zeros_like(v)
    best = (-9.0, 0.0)
    for t in range(1, steps + 1):
        X = np.where(sup, v[None, :], -np.inf)
        a = X.argmax(1)
        lw = X[np.arange(len(F)), a]
        d = np.exp((lw - lw.max()) / 2)
        w, U = np.linalg.eigh(d[:, None] * M * d[None, :])
        p = (w[:-1] / w[-1]) ** n
        num, den = p.sum(), np.abs(p).sum()
        if num / den > best[0]:
            best = (float(num / den), float(num))
        P = U * U                       # d log mu_i / d log w_I = U_{Ii}^2
        D = P[:, :-1] - P[:, -1:]
        g = n * ((D @ p) * den - (D @ np.abs(p)) * num) / den**2
        gv = np.zeros_like(v)
        np.add.at(gv, a, g)
        m = 0.9 * m + 0.1 * gv
        s = 0.99 * s + 0.01 * gv * gv
        v += 0.3 * (m / (1 - 0.9**t)) / (np.sqrt(s / (1 - 0.99**t)) + 1e-12)
        v = np.clip(v, -40, 40)
    return best


def grid(k):
    return downclose([sum(1 << (i * k + j) for j in range(k)) for i in range(k)]
                     + [sum(1 << (i * k + j) for i in range(k)) for j in range(k)])


FAMS = {f"simplex{k}": np.arange(1 << k) for k in (3, 4, 5, 6)}
FAMS |= {"grid3": grid(3), "grid4": grid(4),
         "fano": downclose([0b0000111, 0b0011001, 0b1100001, 0b0101010,
                            0b1010010, 0b1001100, 0b0110100])}


def job_family(a):
    name, n, runs, steps = a
    rng = np.random.default_rng([n, list(FAMS).index(name)])
    b = max(ascend(FAMS[name], n, rng, steps) for _ in range(runs))
    return name, n, runs, b


def job_random(a):
    seed, runs, steps = a
    rng = np.random.default_rng(100 + seed)
    best, done = {n: (-9.0, 0.0, 0) for n in (3, 5, 9)}, 0
    while done < runs:
        V = int(rng.integers(5, 10))
        F = downclose([int(sum(1 << int(x) for x in rng.choice(
            V, int(rng.integers(2, min(V, 5) + 1)), replace=False)))
            for _ in range(int(rng.integers(3, 12)))])
        if len(F) > 110:
            continue
        for n in best:
            best[n] = max(best[n], ascend(F, n, rng, steps) + (len(F),))
            done += 1
    return done, best


def lc(n, k):
    return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1) if 0 <= k <= n else -np.inf


def job_skeleton(a):
    """Largest raw excess and G over odd n for all <= k-subsets of [N].
    On the j-th isotypic part (multiplicity C(N,j) - C(N,j-1)) disjointness of
    a- and b-sets acts as (-1)^j C(N-a-j, b-j), symmetrised below."""
    out = {n: (-9.0, -9.0) for n in (3, 5, 7, 9)}
    for N, k in a:
        parts = []
        for j in range(min(k, N // 2) + 1):
            r = range(j, min(k, N - j) + 1)
            L = np.array([[lc(N - x - j, y - j) + (lc(N - 2 * j, x - j) - lc(N - 2 * j, y - j)) / 2
                           for y in r] for x in r])
            parts.append((j, np.exp(lc(N, j)) * (1 - j / (N - j + 1)), L))
        sc = max(L.max() for _, _, L in parts)
        E, MU = [], []
        for j, mult, L in parts:
            B = (-1) ** j * np.exp(L - sc)
            e = np.linalg.eigvalsh((B + B.T) / 2)
            E.append(e)
            MU.append(np.full(len(e), mult))
        E, MU = np.concatenate(E), np.concatenate(MU)
        i = E.argmax()
        MU[i] -= 1
        for n in out:
            p = MU * (E / E[i]) ** n
            out[n] = (max(out[n][0], float(p.sum())),
                      max(out[n][1], float(p.sum() / np.abs(p).sum())))
    return out


def job_reduction(m):
    D = downclose([3, 5, 6])            # boundary of a triangle
    layers = [(1, D), (2, downclose([3])), (1, downclose([4]))]
    if m == 0:
        w = np.sqrt(sum(c * np.isin(D, K) for c, K in layers))
        A, faces = w[:, None] * disj(D) * w[None, :], len(D)
    else:
        F, u = [(int(i), -1) for i in D], 0
        for c, K in layers:
            for _ in range(c * m):
                F += [(int(i), u) for i in K]
                u += 1
        a, b = np.array(F).T
        A = disj(a) * ((b[:, None] != b[None, :]) | (b[:, None] < 0))
        faces = len(F)
    return m, faces, [excess(A, n) for n in (3, 5, 7)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--procs", type=int, default=8)
    o = ap.parse_args()
    q = o.quick
    with Pool(o.procs) as pool:
        red = pool.map_async(job_reduction, [0, 5, 20, 80] + ([] if q else [200]), 1)
        fam = pool.map_async(job_family, [(f, n, 3 if q else 20, 100 if q else 400)
                                          for f in reversed(FAMS) for n in (3, 5, 7, 11)], 1)
        rnd = pool.map_async(job_random, [(s, 30 if q else 375, 60 if q else 150)
                                          for s in range(8 if q else 32)], 1)
        ks = [(N, k) for N in range(4, 41 if q else 101, 4) for k in range(1, N + 1)]
        ske = pool.map_async(job_skeleton, [ks[i::24] for i in range(24)], 1)
        print("== 1. junk-vertex reduction: sum_{i>=1} r_i^n at n = 3, 5, 7 ==")
        for m, faces, e in red.get():
            print(f"  {'M_w (limit)' if m == 0 else f'complex m={m}':15s} |F|={faces:5d} "
                  + " ".join(f"{x:.6f}" for x in e))
        print("== 2. gradient ascent over decreasing weights, max G (> 0 violates) ==")
        for name, n, runs, (G, raw) in sorted(fam.get()):
            ref = ""
            if name.startswith("simplex"):
                k, x = int(name[7:]), ((1 + 5**0.5) / 2) ** (-2 * n)
                ref = f"  w=1: {((1 - x)**k - 1) / ((1 + x)**k - 1):.6f}"
            print(f"  {name:9s} |F|={len(FAMS[name]):4d} n={n:2d} runs={runs} "
                  f"G={G:.6f} excess={raw:.2e}{ref}")
        print("== 3. random complexes (5-9 vertices, <= 110 faces) ==")
        R = rnd.get()
        print(f"  ascent runs {sum(r[0] for r in R)}")
        for n in (3, 5, 9):
            G, raw, f = max(r[1][n] for r in R)
            print(f"  n={n}: max G={G:.5f} (excess {raw:.2e}, |F|={f})")
        print(f"== 4. k-skeleta of the simplex on N <= {ks[-1][0]} vertices (N = 4, 8, ...), all k ==")
        S = ske.get()
        for n in (3, 5, 7, 9):
            print(f"  n={n}: max excess {max(s[n][0] for s in S):.3e}, max G {max(s[n][1] for s in S):.5f}")


if __name__ == "__main__":
    main()
