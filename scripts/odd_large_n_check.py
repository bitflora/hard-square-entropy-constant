"""Sanity checks for docs/ODD_LARGE_N.md (not part of the proof).

  counts : exact i(B_n) for the double cover B_n = Z^2/<(2n,0),(n,n)> of the odd torus,
           with E_n = i(B_n)/kappa^(2n^2) - 1 and Q_n = 1 - a_2(n)^2/i(B_n).
  tree   : Weitz's self-avoiding-walk tree on B_3, with a pinning rule that depends only
           on step directions, reproduces the exact occupation probability at several z.
"""
import sys
from fractions import Fraction
import numpy as np


def counts():
    K = Fraction("1.50304808247533226432206632947555368938578103861030")
    for n in (3, 5, 7, 9):
        L = 2 * n
        st = np.array([m for m in range(1 << L) if m & ((m >> 1) | ((m & 1) << (L - 1))) == 0])
        pos = {int(s): i for i, s in enumerate(st)}
        T = ((st[:, None] & st[None, :]) == 0).astype(float)
        mask = (1 << L) - 1
        perm = np.array([pos[((int(s) << n) | (int(s) >> n)) & mask] for s in st])
        P = np.linalg.matrix_power(T, n // 2)          # T^n = P T P, P symmetric
        iB = float(np.sum((P @ T) * P[:, perm].T))     # tr(T^n U^n)
        st1 = np.array([m for m in range(1 << n) if m & ((m >> 1) | ((m & 1) << (n - 1))) == 0])
        T1 = ((st1[:, None] & st1[None, :]) == 0).astype(float)
        a = float(np.trace(np.linalg.matrix_power(T1, n)))
        k = float(K ** (2 * n * n))
        print(f"n={n} a_2={a:.10g} i(B)={iB:.12g} E={iB / k - 1:.4e} Q={1 - a * a / iB:.4e} "
              f"eps_n={a / k ** 0.5 - 1:.4e}", flush=True)


def tree():
    n = 3
    D = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    red = lambda x, y: ((x % n), (y % n), (x + y) % 2)
    V = [(x, y, l) for x in range(n) for y in range(n) for l in (0, 1)]
    ix = {v: i for i, v in enumerate(V)}
    nb = [[ix[((x + d[0]) % n, (y + d[1]) % n, 1 - l)] for d in D] for x, y, l in V]
    N = len(V)
    adj = [sum(1 << j for j in r) for r in nb]
    cnt, cnt0 = [0] * (N + 1), [0] * (N + 1)
    ok = np.ones(1 << N, bool)
    I = np.arange(1 << N)
    for i in range(N):
        ok &= ~(((I >> i & 1) == 1) & ((I & adj[i]) != 0))
    S = I[ok]
    pc = sum(S >> i & 1 for i in range(N))
    for k in range(N + 1):
        cnt[k], cnt0[k] = int((pc == k).sum()), int(((pc == k) & (S & 1 == 1)).sum())
    zs = np.array([0.2, 0.5, 1.0])
    nodes = 0

    def R(v, back, out):                 # out[w] = direction taken when leaving w on the path
        nonlocal nodes
        nodes += 1
        r = zs.copy()
        for d in range(4):
            if d == back:
                continue
            w = nb[v][d]
            if w in out:                 # closes a cycle at w: arriving direction seen from w
                if (d + 2) % 4 > out[w]:
                    continue             # pinned empty
                return zs * 0            # pinned occupied: v is empty
            out[v] = d
            r = r / (1 + R(w, (d + 2) % 4, out))
            del out[v]
        return r

    r = R(0, -1, {})
    ex = [sum(cnt0[k] * z ** k for k in range(N + 1)) / sum(cnt[k] * z ** k for k in range(N + 1)) for z in zs]
    print("tree nodes", nodes, "max |tree - exact| =", np.abs(r / (1 + r) - ex).max(), "i(B_3) =", sum(cnt))


{"counts": counts, "tree": tree}[sys.argv[1]]()
