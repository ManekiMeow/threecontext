"""Small exact checks for the probability floor in TT_HIGH_FLOOR.md."""

from fractions import Fraction as Q
from math import comb, isqrt

# Off-diagonal entries other than +1, after even parity switches.
CASES = {
    "empty": (),
    "edge": ((0, 1),),
    "two disjoint edges": ((0, 1), (2, 3)),
    "two-edge path": ((0, 1), (1, 2)),
    "three disjoint edges": ((0, 1), (2, 3), (4, 5)),
    "two-edge path and edge": ((0, 1), (1, 2), (3, 4)),
    "three-edge path": ((0, 1), (1, 2), (2, 3)),
    "star": ((0, 1), (0, 2), (0, 3)),
    "triangle": ((0, 1), (1, 2), (2, 0)),
    "large positive edge": ((0, 1),),
}


def determinant(g):
    """Fraction-free elimination for these positive definite examples."""
    a = [row[:] for row in g]
    previous = 1
    n = len(a)
    for k in range(n):
        pivot = a[k][k]
        assert pivot > 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                x = pivot * a[i][j] - a[i][k] * a[k][j]
                assert x % previous == 0
                a[i][j] = x // previous
        previous = pivot
    return previous


def check():
    assert min(comb(k, 2) + comb(9 - k, 2) for k in range(10)) == 16
    for name, edges in CASES.items():
        g = [[9 if i == j else 1 for j in range(9)] for i in range(9)]
        special = name == "large positive edge"
        for i, j in edges:
            g[i][j] = g[j][i] = 5 if special else -3
        d = determinant(g)
        assert (isqrt(d) ** 2 == d) == special
        print(name, d)

    # In the special case h^T G^{-1} h <= ||h||^2/8 + (h_0-h_1)^2/16.
    assert Q(9 + 8 * 6, 8) + Q(4**2, 16) < 9
    for k, upper in ((8, 4), (9, 5), (10, 7)):
        coef = Q(10 + upper, 4 * k * upper)
        assert 2 * coef * upper < 1
        value = k - Q(1, 2) - upper + coef * upper**2
        assert value >= Q(21, 4)
        print("K", k, "variance factor", value)

    gap = Q(16, 81) * Q(21, 4)
    a, b = Q(47, 50), Q(7, 5)
    bound = Q(1781, 200)
    majorant = (
        9 * a + 9 * (1 - a * a) / (2 * a) - (gap + 9 * (1 - a * a) ** 2) / (2 * a * (a + b) ** 2)
    )
    assert gap == Q(28, 27)
    assert b > 1 and bound > b and (bound - b) ** 2 > 8 * (9 - b * b)
    assert majorant < bound
    floor = (1 - (bound - 8) ** 2) / 9
    assert floor > Q(1, 50)
    print("nuclear norm below", bound, "probability above", floor)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check()
