"""f64 prototype of CTMRG on the 45-degree rotated lattice (z = 1).

Decimate the odd sublattice of Z^2. Each odd site sits at the centre of a
diagonal square of even sites, and summing it out leaves a 2-state IRF model on
the even sublattice (whose axes are the diagonals of Z^2) with face weight

    W(a,b,c,d) = 1 + [a = b = c = d = 0]      (z = 1)

and no exclusion between IRF neighbours (they are diagonal in Z^2). Baxter's CTM
on this model has corners bounded by diagonal rays of Z^2: a different
truncation from the axis-aligned CTM in ctmrg.rs. There are N/2 faces, so
kappa = sqrt(kappa_face).

Matrices (sector = centre / first spin): A(a) diagonal, F(a,b) n_a x n_b, now
with F(1,1) != 0. Write Ft for the full symmetric n x n matrix [[F00,F01],[F10,F11]]
and At = diag(A0, A1). One step:

    Al(1) = Ft At Ft,  Al(0) = Al(1) + [F00 A0 F00 in the (0,0) block]
    F'(a,b) = Ft + [a=b=0] [F00 in the (0,0) block]
    keep the n largest eigenvalues of Al(0), Al(1) together;
    F(a,b) <- P(a)^T F'(a,b) P(b)

    kappa_face = [sum a^4] [Tr Bt^4 + Tr B00^4] / ||At Ft At||_F^4,  B = sqrt(A) F sqrt(A)
"""
import sys
import numpy as np

KAPPA = 1.5030480824753322643220663294755536893857810386103050620281017


def step(a0, a1, F, nkeep):
    n0 = len(a0)
    At = np.concatenate([a0, a1])
    G = F @ (At[:, None] * F)
    Al1 = G
    Al0 = G.copy()
    Al0[:n0, :n0] += F[:n0, :n0] @ (a0[:, None] * F[:n0, :n0])
    w0, v0 = np.linalg.eigh(Al0)
    w1, v1 = np.linalg.eigh(Al1)
    allw = sorted([(w, 0, i) for i, w in enumerate(w0)] + [(w, 1, i) for i, w in enumerate(w1)], reverse=True)
    sel = allw[:nkeep]
    s0 = [i for w, s, i in sel if s == 0]
    s1 = [i for w, s, i in sel if s == 1]
    top = allw[0][0]
    P0, P1 = v0[:, s0], v1[:, s1]
    F00p = F.copy()
    F00p[:n0, :n0] += F[:n0, :n0]
    f00 = P0.T @ F00p @ P0
    f01 = P0.T @ F @ P1
    f11 = P1.T @ F @ P1
    Fn = np.block([[f00, f01], [f01.T, f11]])
    Fn /= np.abs(Fn).max()
    drop = allw[nkeep][0] / top if len(allw) > nkeep else 0.0
    return w0[s0] / top, w1[s1] / top, Fn, drop, min(w0.min(), w1.min()) / top


def kappa(a0, a1, F):
    n0 = len(a0)
    At = np.concatenate([a0, a1])
    s = np.sqrt(At)
    B = s[:, None] * F * s[None, :]
    B2 = B @ B
    B00 = B[:n0, :n0]
    B002 = B00 @ B00
    N2 = (B2 * B2).sum() + (B002 * B002).sum()
    N1 = (At ** 4).sum()
    D = ((At[:, None] * F * At[None, :]) ** 2).sum()
    return np.sqrt(N1 * N2 / D ** 2)


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    a0, a1, F = np.array([1.0]), np.array([1.0]), np.ones((2, 2))
    for n in range(2, nmax + 1):
        kold = kappa(a0, a1, F)
        for it in range(2000):
            a0, a1, F, drop, wmin = step(a0, a1, F, n)
            k = kappa(a0, a1, F)
            if abs(k - kold) < 1e-15 and it > 3:
                break
            kold = k
        err = KAPPA - k
        print(f"n {n:3d} ({len(a0)},{len(a1)}) it {it:4d} kappa {k:.16f} err {err:+.2e} "
              f"a_n {min(a0.min(), a1.min()):.2e} drop {drop:.2e} minev {wmin:+.1e}")


if __name__ == "__main__":
    main()
