"""Exact checks for docs/ODD_LARGE_N.md §5. Run with Python 3.9 or later.

Only the tilt certificate uses fractional powers, bounded here by integer
comparisons. The finite box uses integer counts and rational probabilities.
"""
from fractions import Fraction as F
from math import factorial, prod


def require(condition):
    if not condition:
        raise ArithmeticError("certificate failed")


def contraction():
    beta, t = F(57, 100), F(197, 500)
    # After the first omitted term the Taylor tail has ratios at most t/10.
    lo = sum(t**j / factorial(j) for j in range(9))
    hi = lo + t**9 / factorial(9) / (1 - t / 10)
    require(lo**-2 < F(4548, 10000))
    h = F(3, 4)

    def check(a, b, u, v, r, s, c, bound):
        # Tangency point x, upper bounds y_i for x_i^0.43 and C for P(x)^0.57.
        x = [F(i, 10000) for i in (u, u, v)]
        y = [F(i, 100000) for i in (r, r, s)]
        C = F(c, 100000)
        require(all(0 < z <= F(1, 2) for z in x))
        require(all(w > 0 for w in y) and C > 0)
        q = prod(1 - z for z in x)
        require(C**100 >= (q / (1 + q))**57)
        require(all(w**100 >= z**43 for z, w in zip(x, y)))
        terms = [a * y[0], a * y[1], b * y[2]]
        total = sum(terms)
        delta = 0
        for z, term in zip(x, terms):
            slope = (1 - beta) * term / (total * z) - beta / ((1 + q) * (1 - z))
            delta += max(-z * slope, (F(1, 2) - z) * slope)
        require(0 <= delta < 1 and C * total < bound * (1 - delta))

    check(hi, h / lo, 3274, 851, 61871, 34664, 49647, 1)
    check(1 / lo, hi / h, 1362, 4315, 42433, 69670, 50139, 1)
    check(1, 1, 2609, 2609, 56116, 56116, 49151, F(84, 100))


def probabilities(a, b, width):
    """Conditional event probabilities in [-b,b] x [-a,a] at activity one."""
    require(a >= 1 and b >= 1 and 1 <= width <= b + 1)
    height = 2 * a + 1
    masks = [0]
    for y in range(height):
        masks += [m | (1 << y) for m in masks if not ((m << 1) & (1 << y))]
    index = {m: i for i, m in enumerate(masks)}
    pairs = [[(index[m ^ (1 << y)], i) for i, m in enumerate(masks) if m & (1 << y)]
             for y in range(height)]

    def transfer(v):
        # g(U) = sum of v(S) over S containing U. Then inclusion-exclusion
        # gives sum_{U subset T} (-1)^|U| g(U) = sum_{S disjoint T} v(S).
        w = v.copy()
        for edges in pairs:
            for low, high in edges:
                w[low] += w[high]
        for edges in pairs:
            for low, high in edges:
                w[high] = w[low] - w[high]
        return w

    out = {}
    for s in (0, 1):
        # Outside the box every site of parity s is occupied.
        def restrict(v, x):
            forbidden = sum(1 << y for y in range(height)
                            if (x + y - a) % 2 != s and (abs(x) == b or y in (0, height - 1)))
            return [0 if m & forbidden else n for m, n in zip(masks, v)]

        right = restrict([1] * len(masks), b)
        suffix = {b: right}
        for x in range(b - 1, -1, -1):
            right = restrict(transfer(right), x)
            if x < width:
                suffix[x] = right
        for pin in (0, 1):
            # Reflection gives the left counts at x=0. Pin the central site.
            left = [n if ((m >> a) & 1) == pin else 0 for m, n in zip(masks, suffix[0])]
            for x in range(width):
                if x:
                    left = restrict(transfer(left), x)
                weights = [l * r for l, r in zip(left, suffix[x])]
                if x == 0:
                    z = sum(weights)
                require(z > 0 and sum(weights) == z)
                for j in (0, 1):
                    count = sum(weights[i] for _, i in pairs[a + j])
                    out[s, pin, x, j] = F(z - count if (x + j) % 2 else count, z)
    return out


def covariance():
    width = 25
    v = [min(i + 1, width - i, 10) for i in range(width)]
    p = probabilities(10, 33, width)
    lower = upper = 0
    for d in range(width):
        factor = (1 if d == 0 else 2) * sum(x * y for x, y in zip(v, v[d:]))
        lower += factor * max(0, p[1, 1, d, 1] - p[0, 0, d, 1])
        upper += factor * (p[0, 1, d, 0] - p[1, 0, d, 0])
    require(upper > 0 and 10000 * lower > 4658 * upper)
    return lower / upper


if __name__ == "__main__":
    contraction()
    print("Contractions verified, theta < 0.4548")
    print("R_f > 0.4658, lower bound rounded down to millionths:", int(covariance() * 10**6))
