"""f64 prototype of VUMPS for hard squares on the symmetric row transfer matrix.

IRF form: the bond at a cut through site i carries (sigma_i, alpha), sector 0
first (chi0 states), then sector 1 (chi1). An MPS step from cut i-1 to cut i is
one chi x chi matrix F with F[1-sector rows, 1-sector cols] = 0 (exclusion).
Reflection symmetry gives A_R = A_L^T, AC symmetric, R = L.

  T channel  : L -> mask(A_L^T L A_L)          (mask = zero the 11 block)
  H_AC       : X -> mask(L X L)                 (X symmetric, 11 block zero)
  H_C        : Y -> blockdiag(L Y L)            (Y block diagonal, symmetric)
  kappa(chi) = lambda_AC / lambda_C
"""
import sys
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh, eigs

KAPPA = "1.50304808247533226432206632947555368938578103861030506202810173593385"


def mask(x, c0):
    x = x.copy()
    x[c0:, c0:] = 0
    return x


def bdiag(x, c0):
    y = np.zeros_like(x)
    y[:c0, :c0] = x[:c0, :c0]
    y[c0:, c0:] = x[c0:, c0:]
    return y


def sym(x):
    return 0.5 * (x + x.T)


def dom(op, x0, chi, tol):
    """Largest algebraic eigenpair of a symmetric operator on chi x chi matrices."""
    n = chi * chi
    lo = LinearOperator((n, n), matvec=lambda v: op(v.reshape(chi, chi)).ravel(), dtype=float)
    w, v = eigsh(lo, k=1, which="LA", v0=x0.ravel(), tol=tol, ncv=min(20, n - 1))
    x = v[:, 0].reshape(chi, chi)
    if np.trace(x) < 0:
        x = -x
    return w[0], x


def dom_ns(op, x0, chi, tol):
    """Dominant eigenpair of a non-symmetric operator (Arnoldi)."""
    n = chi * chi
    lo = LinearOperator((n, n), matvec=lambda v: op(v.reshape(chi, chi)).ravel(), dtype=float)
    w, v = eigs(lo, k=1, which="LR", v0=x0.ravel(), tol=tol, ncv=min(20, n - 1))
    x = np.real(v[:, 0]).reshape(chi, chi)
    if np.trace(x) < 0:
        x = -x
    return np.real(w[0]), x


def polar(m):
    u, _, vt = np.linalg.svd(m, full_matrices=False)
    return u @ vt


class Vumps:
    def __init__(self, c0, c1, rng):
        self.c0, self.c1 = c0, c1
        chi = c0 + c1
        ac = mask(sym(rng.random((chi, chi)) + 0.1), c0)
        self.ac = ac / np.linalg.norm(ac)
        self.c = bdiag(np.eye(chi), c0) / np.sqrt(chi)
        self.l = bdiag(np.eye(chi), c0)
        self.update_al()

    @property
    def chi(self):
        return self.c0 + self.c1

    def update_al(self):
        c0 = self.c0
        chi = self.chi
        al = np.zeros((chi, chi))
        al[:, :c0] = polar(self.ac[:, :c0] @ self.c[:c0, :c0].T)
        al[:c0, c0:] = polar(self.ac[:c0, c0:] @ self.c[c0:, c0:].T)
        self.al = al
        return np.linalg.norm(self.ac - al @ self.c)

    def gauge_c(self):
        """Diagonalise C blockwise; rotate AC, L, A_L consistently."""
        c0 = self.c0
        w = np.zeros((self.chi, self.chi))
        d = np.zeros(self.chi)
        for s in (slice(0, c0), slice(c0, self.chi)):
            e, v = np.linalg.eigh(self.c[s, s])
            idx = np.argsort(-e)
            d[s], w[s, s] = e[idx], v[:, idx]
        self.c = np.diag(d)
        self.ac = w.T @ self.ac @ w
        self.l = w.T @ self.l @ w

    def step(self, tol):
        c0, chi = self.c0, self.chi
        al = self.al
        lam_l, self.l = dom_ns(lambda x: mask(sym(al.T @ mask(sym(x), c0) @ al), c0), self.l, chi, tol)
        L = self.l
        lam_ac, ac = dom(lambda x: mask(sym(L @ mask(sym(x), c0) @ L), c0), self.ac, chi, tol)
        lam_c, cc = dom(lambda x: bdiag(sym(L @ bdiag(sym(x), c0) @ L), c0), self.c, chi, tol)
        self.ac = ac / np.linalg.norm(ac)
        self.c = cc / np.linalg.norm(cc)
        self.gauge_c()
        eps = self.update_al()
        return lam_ac / lam_c, lam_l, eps

    def expand(self, nnew):
        """Grow the bond by up to nnew states chosen from the two-site residual
        projected on the null space of A_L, sectors competing by |eigenvalue|."""
        c0, c1, chi = self.c0, self.c1, self.chi
        al, L, c = self.al, self.l, self.c
        a0 = al[:, :c0]  # chi x c0
        a1 = al[:c0, c0:]  # c0 x c1
        # two-site AC2_b = A_L,b C_b A_L,b^T ; b=0: chi x chi, b=1: c0 x c0
        z0 = a0 @ c[:c0, :c0] @ a0.T
        z1 = a1 @ c[c0:, c0:] @ a1.T
        # H2: (H z)_0 = L z0 L + L[:, :c0] z1 L[:c0, :] ; (H z)_1 = (L z0 L)[:c0, :c0]
        lz0l = L @ z0 @ L
        g0 = lz0l + L[:, :c0] @ z1 @ L[:c0, :]
        g1 = lz0l[:c0, :c0]
        p0 = np.eye(chi) - a0 @ a0.T
        p1 = np.eye(c0) - a1 @ a1.T
        r0 = p0 @ g0 @ p0
        r1 = p1 @ g1 @ p1
        e0, v0 = np.linalg.eigh(r0)
        e1, v1 = np.linalg.eigh(r1)
        cand = [(abs(x), 0, i) for i, x in enumerate(e0)] + [(abs(x), 1, i) for i, x in enumerate(e1)]
        cand.sort(reverse=True)
        cand = cand[:nnew]
        k0 = [i for (_, s, i) in cand if s == 0]
        k1 = [i for (_, s, i) in cand if s == 1]
        n0, n1 = c0 + len(k0), c1 + len(k1)
        n = n0 + n1
        # new index order: old sector-0, new sector-0, old sector-1, new sector-1
        def old_index(i):
            return i if i < c0 else n0 + (i - c0)
        perm = np.array([old_index(i) for i in range(chi)])
        aln = np.zeros((n, n))
        aln[np.ix_(perm[:], perm[:])] = al
        # new columns: rows indexed by old cut states (perm), cols new
        for j, i in enumerate(k0):
            aln[perm, c0 + j] = v0[:, i]
        for j, i in enumerate(k1):
            aln[perm[:c0], n0 + c1 + j] = v1[:, i]
        cn = np.zeros((n, n))
        cn[np.ix_(perm, perm)] = c
        acn = np.zeros((n, n))
        acn[np.ix_(perm, perm)] = self.ac
        ln = np.zeros((n, n))
        ln[np.ix_(perm, perm)] = L
        self.c0, self.c1 = n0, n1
        self.al, self.c, self.ac, self.l = aln, cn, acn, ln
        # small weight on new states so C stays nonsingular-ish
        return len(k0), len(k1)


def agree(x):
    s = "%.16f" % x
    return next((i for i, (a, b) in enumerate(zip(s[2:], KAPPA[2:])) if a != b), 16)


def main():
    rng = np.random.default_rng(1)
    v = Vumps(int(sys.argv[1]) if len(sys.argv) > 1 else 2, int(sys.argv[2]) if len(sys.argv) > 2 else 1, rng)
    sizes = [3, 4, 5, 6, 8, 10, 12, 15, 18, 22, 27, 33, 40, 48, 58]
    for target in sizes:
        if target > v.chi:
            v.expand(target - v.chi)
        for it in range(200):
            k, lam_l, eps = v.step(1e-14)
            if eps < 1e-13 and it > 2:
                break
        print(f"chi={v.chi:3d} ({v.c0},{v.c1}) it={it+1:3d} kappa={k:.16f} lamL={lam_l:.16f} "
              f"eps={eps:.1e} agree={agree(k)} smallest C={np.diag(v.c)[[v.c0-1, v.chi-1]]}")


if __name__ == "__main__":
    main()
