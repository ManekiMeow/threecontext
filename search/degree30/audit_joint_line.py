"""Exact scalar certificate for the joint angle and overlap bound."""

from fractions import Fraction as Q
from math import comb

from audit_angle_all import convert


def polynomial(z, v, side):
    # m=z*a, w=z*b. Cancel the common z^2, including at z=0.
    a, b = (Q(2, 3) * v, Q(1, 2)) if side else (Q(2, 3), v / 2)
    m, w = z * a, z * b
    r = Q(1, 2) - m + w
    t = 2 * a * a + (a - b) ** 2
    d = 2 * b * b * (1 + w) ** 2 - a * a + 2 * m * m * a * a
    s = m - m * m - w * w
    k = Q(2, 5)
    return (
        t * (Q(47, 48) * (1 - r) - (Q(35, 48) + 2 * k) * 2 * r * s) - 2 * r * (1 - r) ** 2 * k * d
    )


def coefficients(side):
    # Values on a tensor grid determine the polynomial of bidegree (5,7).
    grid = [[polynomial(Q(i, 5), Q(j, 7), side) for j in range(8)] for i in range(6)]
    return [
        [
            sum(
                x * y * grid[i][j]
                for i, x in enumerate(convert(5, k))
                for j, y in enumerate(convert(7, l))
            )
            for l in range(8)
        ]
        for k in range(6)
    ]


def halves(rows):
    """Subdivide every row in the Bernstein basis at its midpoint, then transpose."""

    def left(row):
        return [
            sum(comb(i, j) * x for j, x in enumerate(row[: i + 1])) / 2**i for i in range(len(row))
        ]

    return [
        list(zip(*(left(row) for row in rows), strict=True)),
        list(zip(*(left(row[::-1])[::-1] for row in rows), strict=True)),
    ]


def check(rows, depth=0):
    lo = min(map(min, rows))
    if lo > 0:
        return [(depth, lo)]
    assert depth < 6
    return [
        leaf for part in halves(rows) for child in halves(part) for leaf in check(child, depth + 1)
    ]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for side in (0, 1):
        leaves = check(coefficients(side))
        assert all(isinstance(value, Q) for _, value in leaves)
        print(
            side,
            len(leaves),
            max(depth for depth, value in leaves),
            min(value for depth, value in leaves),
        )
