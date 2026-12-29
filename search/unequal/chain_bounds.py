"""Small rational projection certificates for nested neighborhoods.

The integer multipliers pertain only to relations of the (1+3m)-vector
Gram matrix. Run with Python's standard library. No optimizer required.
"""

from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path


def equations(m):
    # Labels of psi, f_i, Y f_i, Z f_i.
    for i in range(1, m + 1):
        for v in (i, i + m, i + 2 * m):
            yield [(0, v, 1), (i, i, -1)]
        for y in (i + m, i + 2 * m):
            yield [(i, y, 1), (y, y, -1)]
        yield [(i + m, i + 2 * m, 1)]
        for j in range(1, m + 1):
            if i < j:
                yield [(i, j, 1)]
            if i != j:
                for h in (m, 2 * m):
                    yield [(i, j + h, 1), (i + h, j + h, -1)]
    for i, j in combinations(range(1, m + 1), 2):
        yield [(i + m, j + 2 * m, 1)]


def verify(m, mu, den, weights):
    n = 1 + 3 * m
    a = [[0] * n for _ in range(n)]
    # Construct 2 den mu.denominator times the separating matrix.
    a[0][0] = 2 * den * mu.numerator
    for i in range(1, m + 1):
        a[i][i] = -2 * den * mu.denominator
    for k, row in zip(weights, equations(m), strict=True):
        for i, j, c in row:
            a[i][j] -= k * c * mu.denominator
            a[j][i] -= k * c * mu.denominator
    # Fraction-free Schur complements. The successive pivots are
    # the leading determinants of the original positive scaling.
    prev = 1
    for r in range(n):
        pivot = a[r][r]
        if pivot <= 0:
            raise ValueError((m, r, pivot))
        for i in range(r + 1, n):
            for j in range(r + 1, n):
                a[i][j], rem = divmod(a[i][j] * pivot - a[i][r] * a[r][j], prev)
                if rem:
                    raise ValueError((i, j, rem))
        prev = pivot
    return n


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("chain.json").read_text())
    for m, cost in enumerate(("2/5", "24/25", "8/5", "23/10", "3"), 2):
        cap, den, weights = data[str(m)]
        mu = Fraction(cap)
        if type(den) is not int or any(type(w) is not int for w in weights):
            raise TypeError("expected integer multipliers")
        if m - 9 * mu != Fraction(cost) or den <= 0:
            raise ValueError((m, cap, den))
        n = verify(m, mu, den, weights)
        print(m, "mass <", mu, "deficit >", cost, "positive pivots", n)
