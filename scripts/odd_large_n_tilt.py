"""Numerical tilted contraction check for the self-avoiding-walk tree (z <= 1).

Used in docs/ODD_LARGE_N.md. For children (p1,p2,p3) in [0,1/2]^3, q = prod(1-p_i),
p_u = q/(1+q), check by branch and bound (floats, with a 1e-9 safety margin) that
    F = p_u^B * sum_i a_i p_i^(1-B) <= bound
for the weights a below. p_u decreases and p_i^(1-B) increases in p, so on a cell
F <= p_u(lower corner)^B * sum a_i (upper corner)^(1-B).

For an exact proof at the parameters of §5 see odd_large_n_exact.py.

Usage: python scripts/odd_large_n_tilt.py T KAPPA B
"""
import math
import sys

import numpy as np

T, K, b = (float(v) for v in sys.argv[1:4])


def certify(name, a, bound):
    """Float branch and bound with a 1e-9 safety margin; the weights are rounded up."""
    af = [x * (1 + 1e-12) for x in a]
    n = 8
    h = 0.5 / n
    g = np.arange(n) * h
    lo = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1).reshape(-1, 3)
    cells = 0
    while len(lo):
        cells += len(lo)
        q = np.prod(1 - lo, axis=1)
        up = (q / (1 + q)) ** b * ((lo + h) ** (1 - b) @ np.array(af))
        lo = lo[up > bound - 1e-9]
        if len(lo) > 4e6 or h < 1e-6:
            print(name, "NOT certified", len(lo), h)
            return False
        h /= 2
        off = np.array([[i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1)]) * h
        lo = (lo[:, None, :] + off[None]).reshape(-1, 3)
    print(f"{name}: F <= {bound} certified, {cells} cells")
    return True


e = math.exp(T)
ok = certify("tilt, last step N/E", [e, e, K / e], 1.0)
ok &= certify("tilt, last step S/W", [1 / e, 1 / e, e / K], 1.0)
ok &= certify("no tilt", [1, 1, 1], 0.84)
print("theta = exp(-2T) =", math.exp(-2 * T), "ALL CERTIFIED" if ok else "FAILED")
