"""Numerical lower bound for the axial decay rate R of plane hard squares (z = 1).

Used in docs/ODD_LARGE_N.md. With c(j,y) = Cov(s_(0,0), s_(j,y)) in the plane and
chat = (-1)^(j+y) c >= 0, any f = sum_y a_y (-1)^y s_(0,y) with a_y >= 0 gives
    R >= sum a_y a_y' chat(1,y-y') / sum a_y a_y' chat(0,y-y').
Plane expectations are enclosed by the two extremal boundary conditions on a
finite box (FKG in the sublattice-flipped order). The float calculation uses
an absolute margin EPS = 1e-9. The total number of operations times 2^-53
already exceeds that margin for the 29-row example. For a proof with an
independent integer calculation and different weights see odd_large_n_exact.py.

Usage: python scripts/odd_large_n_cov.py HALF_HEIGHT COLUMNS_EACH_SIDE WINDOW
"""
import math
import sys

import numpy as np

a, b, W = (int(v) for v in sys.argv[1:4])
H = 2 * a + 1
EPS = 1e-9
F = [1, 2]
while len(F) < H + 2:
    F.append(F[-1] + F[-2])          # F[m] = number of independent sets of the path P_m


def down(x, k):
    """x rounded down to k decimals."""
    return f"{math.floor(x * 10 ** k) / 10 ** k:.{k}f}"


def up(x, k):
    """x rounded up to k decimals."""
    return f"{math.ceil(x * 10 ** k) / 10 ** k:.{k}f}"


def enum(m):                          # site 0 most significant; bit i of the mask = site i
    p, q = np.zeros(1, np.int64), np.array([0, 1], np.int64)
    if m == 0:
        return p
    for _ in range(m - 1):
        p, q = q, np.concatenate([q << 1, (p << 2) | 1])
    return q


IDX = enum(H)


def mv(x):
    """S x, returned with the site order reversed (S commutes with the reflection)."""
    X = x.reshape(1, -1)
    for k in range(H):
        m = H - k
        n0 = F[m - 1]
        o0, o1 = X[:, :n0], X[:, n0:]
        nk = 1 if k == 0 else F[k - 1]
        Y = np.empty((o0.shape[0] + nk, n0))
        Y[:o0.shape[0]] = o0
        Y[:o0.shape[0], :o1.shape[1]] += o1
        Y[o0.shape[0]:] = o0[:nk]
        X = Y
    return X.ravel()


EV = sum(1 << i for i in range(H) if (i - a) % 2 == 0)
OD = ((1 << H) - 1) ^ EV
ENDS = (1 << (H - 1)) | 1


def side(cols, s):
    """Weights on the last column of cols. s = 0: even sublattice occupied outside the
    box, so odd cells next to the boundary are empty; s = 1: the opposite."""
    x = None
    for col in cols:
        ev, od = (EV, OD) if col % 2 == 0 else (OD, EV)
        bad = od if s == 0 else ev
        first = x is None
        x = np.ones(len(IDX)) if first else mv(x)
        x[(IDX & (bad if first else bad & ENDS)) != 0] = 0
        x /= x.sum()
    return x


def bit(i):
    return (IDX >> i & 1) == 1


half = W // 2 + 1
RG = range(a - half, a + half + 1)


def run(s):
    L, R1 = side(range(-b, 1), s), side(range(b + 1, 0, -1), s)
    w = L * mv(R1)                    # L, R1 are reflection symmetric, so the reversal is harmless
    z = w.sum()
    p0 = {i: w[bit(i)].sum() / z for i in RG}
    c0, c1 = {}, {}
    for i in RG:
        sel = bit(i)
        wi = np.where(sel, w, 0)
        t = mv(np.where(sel, L, 0)) * R1   # reversed: site j of column 1 is bit H-1-j
        for j in RG:
            c0[i, j] = wi[bit(j)].sum() / z
            c1[i, j] = t[bit(H - 1 - j)].sum() / z
    return p0, c0, c1


def main():
    X = [run(0), run(1)]
    m0 = [x[0][a] for x in X]
    rl, rh = min(m0) - EPS, max(m0) + EPS
    print(f"box {H} x {2 * b + 2}; density in [{down(rl, 9)}, {up(rh, 9)}]")

    def chat(col, y):
        i = a - y // 2
        j = i + y
        e = [x[1 + col][i, j] for x in X]
        if (col + y) % 2 == 0:        # same sublattice: s s' monotone; c >= 0
            return min(e) - rh * rh - 2 * EPS, max(e) - rl * rl + 2 * EPS
        m = [x[0][i] for x in X]      # opposite: s (1 - s') monotone; c <= 0
        g = [m[k] - e[k] for k in (0, 1)]
        lo, hi = min(m) - max(g), max(m) - min(g)
        return rl * rl - hi - 4 * EPS, rh * rh - lo + 4 * EPS

    C0, C1 = [chat(0, y) for y in range(W)], [chat(1, y) for y in range(W)]
    for y in range(min(W, 6)):
        print(f"  y={y}: chat(0,y) in [{down(C0[y][0], 7)}, {up(C0[y][1], 7)}]"
              f"  chat(1,y) in [{down(C1[y][0], 7)}, {up(C1[y][1], 7)}]")
    A0 = np.array([[C0[abs(p - q)][1] for q in range(W)] for p in range(W)])
    A1 = np.array([[max(C1[abs(p - q)][0], 0) for q in range(W)] for p in range(W)])
    best = 0
    for al in np.linspace(0, 1.2, 25):   # cosine tapers
        v = np.cos(al * np.pi * (np.arange(W) - (W - 1) / 2) / (W + 1))
        if v.min() >= 0:
            best = max(best, (v @ A1 @ v) / (v @ A0 @ v))
    print(f"window {W}: R >= {down(best - 1e-9, 6)}")


main()
