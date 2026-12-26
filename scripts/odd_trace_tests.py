"""Numerical tests of the odd-cycle trace inequality (docs/ALGEBRAICITY.md §5).

For a family F of subsets of V (bitmasks), M_F[I,J] = [I & J == 0]. Statement
(D): if F is down-closed (a simplicial complex, incl. the empty set), then
    tr M_F^n <= rho(M_F)^n   for every odd n,
i.e. sum_{i>=1} (mu_i / rho)^n <= 0. For F = Ind(H) this is
i(C_n x H) <= mu(H)^n, which implies the odd-n conjecture a_2(n) < kappa^{n^2}.
(D) is false in general (odd_trace_counterexamples.py). The tests below are too
small to show that.

Sections:
  1. graphs H (paths, cycles, grids, random graphs): F = Ind(H)
  2. random down-closed families (non-flag complexes too)
  3. counterexamples without down-closure (rows+columns of a k x k grid)
  4. face-by-face monotonicity of the defect rho^n - tr M^n
  5. the local version (M^n)_II <= rho^n x_I^2 fails (exact diagonals, 300-bit Perron)

Usage: python scripts/odd_trace_tests.py [--quick]
"""
import random
import sys

import numpy as np

QUICK = "--quick" in sys.argv
NS = range(1, 42, 2)


def ind_sets(V, E):
    adj = [0] * V
    for u, v in E:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return [m for m in range(1 << V) if all(not (adj[i] & m) for i in range(V) if m >> i & 1)]


def path(N):
    return N, [(i, i + 1) for i in range(N - 1)]


def cyc(N):
    return N, ([(i, (i + 1) % N) for i in range(N)] if N > 2 else [(0, 1)])


def grid(a, b):
    E = []
    for i in range(a):
        for j in range(b):
            if i + 1 < a:
                E.append((i * b + j, (i + 1) * b + j))
            if j + 1 < b:
                E.append((i * b + j, i * b + j + 1))
    return a * b, E


def downclose(gens):
    out = set()
    for g in gens:
        s = g
        while True:
            out.add(s)
            if s == 0:
                break
            s = (s - 1) & g
    return sorted(out)


def mat(fam):
    st = np.array(sorted(fam))
    return ((st[:, None] & st[None, :]) == 0).astype(float)


def odd_excess(fam):
    """max over odd n of sum_{i>=1} (mu_i/rho)^n  (<= 0 means (D) holds)."""
    w = np.linalg.eigvalsh(mat(fam))
    r = w[:-1] / w[-1]
    vals = [np.sum(r ** n) for n in NS]
    i = int(np.argmax(vals))
    return vals[i], 2 * i + 1


def section1():
    print("== 1. F = Ind(H) ==")
    for name, g in ([(f"P{N}", path(N)) for N in range(1, 15)] + [(f"C{N}", cyc(N)) for N in range(3, 15)]
                    + [(f"grid{a}x{b}", grid(a, b)) for a in range(2, 5) for b in range(a, 5)]):
        v, n = odd_excess(ind_sets(*g))
        print(f"  {name:9s} max odd excess {v: .3e}")
    random.seed(1)
    bad = 0
    T = 500 if QUICK else 3000
    for _ in range(T):
        V = random.randint(1, 9)
        p = random.random()
        E = [(u, v) for u in range(V) for v in range(u + 1, V) if random.random() < p]
        bad += odd_excess(ind_sets(V, E))[0] > 0
    print(f"  random graphs: {T}, violations {bad}")


def section2():
    print("== 2. random down-closed families ==")
    random.seed(7)
    bad = tot = 0
    worst = -1.0
    for _ in range(150 if QUICK else 1000):
        V = random.randint(3, 14)
        m = random.randint(1, 9)
        sz = random.randint(1, max(1, V // 2))
        D = downclose([sum(1 << x for x in random.sample(range(V), sz)) for _ in range(m)])
        if len(D) < 2 or len(D) > 2500:
            continue
        v, _ = odd_excess(D)
        tot += 1
        worst = max(worst, v)
        bad += v > 0
    print(f"  complexes: {tot}, violations {bad}, worst excess {worst:.3e}")


def section3():
    print("== 3. without down-closure: rows + columns of a k x k grid ==")
    for k in (3, 4, 5):
        cell = lambda i, j: 1 << (k * i + j)
        rc = [sum(cell(i, j) for j in range(k)) for i in range(k)] + \
             [sum(cell(i, j) for i in range(k)) for j in range(k)]
        for label, F in (("rows+cols", rc), ("+empty", [0] + rc),
                         ("+empty+cells", [0] + [cell(i, j) for i in range(k) for j in range(k)] + rc),
                         ("down-closure", downclose(rc))):
            v, n = odd_excess(F)
            print(f"  k={k} {label:13s} |F|={len(F):4d} excess {v: .3e} at n={n}{'  VIOLATES' if v > 1e-13 else ''}")


def section4():
    print("== 4. defect rho^n - tr M^n under adding one face ==")
    random.seed(11)
    dec = tot = 0
    for _ in range(40 if QUICK else 300):
        V = random.randint(3, 9)
        fam = {0}
        for _ in range(60):
            cands = [s for s in range(1, 1 << V) if s not in fam
                     and all((s & ~(1 << b)) in fam for b in range(V) if s >> b & 1)]
            if not cands:
                break
            s = random.choice(cands)
            for n in (3, 5, 9):
                w0 = np.linalg.eigvalsh(mat(fam))
                w1 = np.linalg.eigvalsh(mat(fam | {s}))
                d0 = w0[-1] ** n - np.sum(w0 ** n)
                d1 = w1[-1] ** n - np.sum(w1 ** n)
                tot += 1
                dec += d1 < d0 - 1e-9 * max(1.0, abs(d0))
            fam.add(s)
    print(f"  steps {tot}, defect decreased {dec}")


def section5():
    print("== 5. local version fails: Ind(C13), Ind(C14) ==")
    import flint
    flint.ctx.prec = 300
    for N in (13, 14):
        fam = ind_sets(*cyc(N))
        Mi = mat(fam).astype(np.int64)
        L = len(fam)
        w, U = np.linalg.eigh(Mi.astype(float))
        M = flint.arb_mat(Mi.tolist())
        X = flint.arb_mat([[flint.arb(abs(float(u)))] for u in U[:, -1]])
        rho = flint.arb(float(w[-1]))
        Id = flint.arb_mat(L, L, [1 if i == j else 0 for i in range(L) for j in range(L)])
        mid = lambda A: flint.arb_mat([[flint.arb(A[i, j].mid()) for j in range(A.ncols())] for i in range(A.nrows())])
        for it in range(4):  # shifted inverse iteration, midpoints only (non-rigorous, 300-bit)
            Y = mid((M - (rho + (flint.arb(2) ** -200 if it else flint.arb(1e-9))) * Id).solve(X))
            X = mid(Y / sum((Y[i, 0] ** 2 for i in range(L)), flint.arb(0)).sqrt())
            MX = M * X
            rho = flint.arb(sum((X[i, 0] * MX[i, 0] for i in range(L)), flint.arb(0)).mid())
        P = Mi.astype(object)
        Mo = Mi.astype(object)
        for n in range(2, 16):
            P = P.dot(Mo)
            if n in (11, 13, 15):
                rel = max(float(((int(P[k, k]) - rho ** n * X[k, 0] ** 2) / (rho ** n * X[k, 0] ** 2)).mid())
                          for k in range(L))
                print(f"  Ind(C{N}) n={n}: max_I ((M^n)_II - rho^n x_I^2)/(rho^n x_I^2) = {rel: .3e}")


def local_excess(M, rows, ns=range(1, 22, 2)):
    """max over n and k in rows of ((M^n)_kk - rho^n x_k^2) / (rho^n x_k^2)."""
    w, U = np.linalg.eigh(M)
    r = w / w[-1]
    x0 = U[:, -1] ** 2
    best = -np.inf
    for n in ns:
        rel = ((U ** 2) @ (r ** n) - x0) / x0
        best = max(best, rel[rows].max())
    return best


def section6():
    print("== 6. (L'): local inequality at nonempty faces, and at an added face along s ==")
    random.seed(5)
    cases = [("P12", ind_sets(*path(12))), ("C13", ind_sets(*cyc(13))), ("C14", ind_sets(*cyc(14)))]
    for _ in range(60 if QUICK else 400):
        V = random.randint(3, 12)
        m = random.randint(1, 8)
        sz = random.randint(1, max(1, V // 2))
        D = downclose([sum(1 << x for x in random.sample(range(V), sz)) for _ in range(m)])
        if 2 <= len(D) <= 1200:
            cases.append(("rand", D))
    worst = -np.inf
    for _, fam in cases:
        worst = max(worst, local_excess(mat(fam), list(range(1, len(fam)))))  # index 0 is the empty set
    print(f"  {len(cases)} complexes, nonempty faces: worst relative excess {worst:.3e}")
    random.seed(9)
    worst = -np.inf
    tot = 0
    for _, fam in cases[:60]:
        fs = set(fam)
        maximal = [f for f in fam if f and all((f | (1 << b)) == f or (f | (1 << b)) not in fs for b in range(20))]
        sigma = random.choice(maximal)
        base = [f for f in sorted(fam) if f != sigma]
        st = np.array(base + [sigma])
        M = ((st[:, None] & st[None, :]) == 0).astype(float)
        for s in np.linspace(0.05, 1, 20):
            Ms = M.copy()
            Ms[-1, :-1] *= s
            Ms[:-1, -1] *= s
            worst = max(worst, local_excess(Ms, [len(base)]))
            tot += 1
    print(f"  {tot} (complex, maximal face, s) triples: worst relative excess at the added face {worst:.3e}")


def lprime_path(fam, sigma, svals=(1e-3, 0.1, 0.3, 0.5, 0.7, 0.9, 1.0), ns=range(1, 40, 2)):
    st = np.array(sorted(fam) + [sigma])
    M = ((st[:, None] & st[None, :]) == 0).astype(float)
    worst = -np.inf
    for s in svals:
        Ms = M.copy()
        Ms[-1, :-1] *= s
        Ms[:-1, -1] *= s
        w, U = np.linalg.eigh(Ms)
        r = w / w[-1]
        c = U[-1, :] ** 2
        for n in ns:
            worst = max(worst, np.sum(c[:-1] * r[:-1] ** n) / c[-1])
    return worst


def section7():
    print("== 7. (L') adversarial cases and the weighted recursive class ==")
    for k in (6, 9, 12):  # boundary of a simplex + the full simplex: b = e_empty
        fam = list(range((1 << k) - 1))
        print(f"  boundary of {k}-simplex + top face: worst (L') excess {lprime_path(fam, (1 << k) - 1):.3e}")
    for N in (13, 14, 15, 16):  # Ind(C_N) + an edge face: b = 1_{Ind(P_{N-2})}
        print(f"  Ind(C{N}) + edge {{0,1}}: worst (L') excess {lprime_path(ind_sets(*cyc(N)), 0b11):.3e}")
    A = np.array([[1.0, 1.0], [1.0, 0.0]])
    rng = np.random.default_rng(0)
    wD = wL = -np.inf
    T = 80 if QUICK else 400
    for _ in range(T):
        N = np.array([[1.0]])
        for _ in range(rng.integers(2, 10)):
            m = N.shape[0]
            mode = rng.integers(0, 3)
            w = rng.random(m) if mode == 0 else ((rng.random(m) < 0.5).astype(float) if mode == 1 else rng.random(m) ** 3)
            d = np.sqrt(np.concatenate([np.ones(m), w]))
            N = d[:, None] * np.kron(A, N) * d[None, :]
        ev, U = np.linalg.eigh(N)
        r = ev / ev[-1]
        x0 = U[:, -1] ** 2
        live = x0 > 1e-10
        live[0] = False
        for n in range(1, 30, 2):
            wD = max(wD, np.sum(r[:-1] ** n))
            if live.any():
                wL = max(wL, np.max((((U ** 2) @ (r ** n) - x0) / np.maximum(x0, 1e-300))[live]))
    print(f"  {T} weighted recursive matrices: worst (D) excess {wD:.3e}, worst local excess at live non-root coords {wL:.3e}")


if __name__ == "__main__":
    if "--only6" in sys.argv:
        section6()
        sys.exit()
    if "--only7" in sys.argv:
        section7()
        sys.exit()
    section1()
    section2()
    section3()
    section4()
    if not QUICK:
        section5()
    section6()
    section7()
