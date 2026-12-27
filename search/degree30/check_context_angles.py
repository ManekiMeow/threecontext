"""Exact signs for the two angle costs at a ten-event context."""

from fractions import Fraction as F
from math import comb


def coefficients(values):
    """Bernstein coefficients from values at 0,1,...,n."""
    d = len(values) - 1
    w = [F(0)] * len(values)
    for i, f in enumerate(values):
        p = [F(f)]
        for j in range(len(values)):
            if i != j:
                p = [(u - j * v) / (i - j) for u, v in zip([0] + p, p + [0])]
        w = [x + y for x, y in zip(w, p)]
    return [sum(F(comb(i, j), comb(d, j)) * w[j] for j in range(i + 1)) for i in range(d + 1)]


def cut(row):
    lo, hi = [], []
    while row:
        lo.append(row[0])
        hi.append(row[-1])
        row = [(x + y) / 2 for x, y in zip(row, row[1:])]
    return lo, hi[::-1]


def split(grid):
    return [list(zip(*s)) for s in zip(*(cut(row) for row in grid))]


def prove(grid, depth=0):
    if min(map(min, grid)) >= 0:
        return 1
    assert depth < 3
    return sum(prove(s, depth + 1) for g in split(grid) for s in split(g))


def check(f):
    # Bidegree (8,4) on each triangle.
    rows = [coefficients([f(x, y) for y in range(5)]) for x in range(9)]
    return prove([coefficients(col) for col in zip(*rows)])


def certify(a, b, c, l):
    a, b, c, l = map(F, (a, b, c, l))

    def polynomial(x, v):
        D = 1 - x * x * v * v
        T = D - 4 * (1 - x * x) * v * (1 - v)
        J = D - 2 * (1 - x * x) * v
        P = x * (1 - v * v)
        return (
            4 * a * T * D
            + b * T * T
            + c * (T - F(23, 25) * D) ** 2
            - 4 * J * J
            - 16 * P * P
            - 8 * l * J * P
        )

    count = 0
    for sign in (-1, 1):
        count += check(lambda r, w: polynomial(r, (1 + sign * r * w) * F(1, 2)))
        count += check(lambda r, w: polynomial(r * w, (1 + sign * r) * F(1, 2)))
    return count


if __name__ == "__main__":
    data = [
        ("3.46", "6.22", 0, 0),
        ("3.11", "9.8", 0, 0),
        ("3.67", "14.9", 0, ".7"),
        ("2.7", "3.61", ".5", "-.7"),
    ]
    counts = [certify(*row) for row in data]
    assert counts == [10, 13, 16, 13]
    print("Nonnegative Bernstein coefficients on", sum(counts), "boxes.")
    s = F("1.132")
    q = lambda t: 4 * (t - F(".901")) ** 2 - F(".49") * (t - F(225, 224)) * (t + F(9, 4))
    assert q(s) > 0 and 8 * (s - F(".901")) - F(".49") * (2 * s + F(9, 4) - F(225, 224)) > 0
