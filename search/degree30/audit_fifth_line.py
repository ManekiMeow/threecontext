"""Exact scalar certificate for a lower line on the corrected fifth moment."""

from fractions import Fraction as F

from audit_angle_all import convert
from audit_joint_line import halves


def poly(t, x, v, d):
    return v**3 + (F(15, 64) - F(7, 9) * (F(3, 4) - t) - x**5) * d**2


def low(u, z):
    x = F(19, 100) + F(2, 25) * u
    t = F(1, 2) - F(16, 3) * x**3
    return poly(t, x, 9 * x**3, F(3, 4) * t)


def high(u, z):
    y = F(39, 50) + F(11, 50) * u
    t = F(3, 4) * y**2
    x = F(3, 4) * y * z
    return poly(t, x, x**3 + F(3, 4) - F(3, 2) * t, t - x**2)


def grid(f, n, m):
    vals = [[f(F(i, n), F(j, m)) for j in range(m + 1)] for i in range(n + 1)]
    return [
        [
            sum(
                a * b * vals[i][j]
                for i, a in enumerate(convert(n, k))
                for j, b in enumerate(convert(m, l))
            )
            for l in range(m + 1)
        ]
        for k in range(n + 1)
    ]


def check(rows, depth=0):
    lo = min(map(min, rows))
    if lo >= 0:
        return [(depth, lo)]
    assert depth < 9, (depth, lo)
    return [
        v
        for part in halves(rows)
        for block in halves(part)
        for v in check(block, depth + 1)
    ]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for f, n, m in ((low, 11, 1), (high, 9, 7)):
        items = check(grid(f, n, m))
        print(
            f.__name__, len(items), max(i for i, _ in items), min(v for _, v in items)
        )
