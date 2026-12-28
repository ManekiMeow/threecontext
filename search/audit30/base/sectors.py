"""Standard-library exact arithmetic tests for the sector inequalities.

These independent identities use interpolation in the scalar parameters.
The rows themselves are compared to the full pinned model by rebuild.py.
"""

from fractions import Fraction as Q
from itertools import product
from rebuild import cap, corner


def add_outer(mat, factor, vector):
    for i, x in enumerate(vector):
        for j, y in enumerate(vector):
            mat[i][j] += factor * x * y


def sector(t, k, m, q):
    # The matrix equality is polynomial after multiplying by m.
    # This function is algebraic; sampled parameters need not be feasible.
    L = Q(10 * k, 9)
    gram = [[0] * 4 for _ in range(4)]
    add_outer(gram, 9, (0, m, t, 1))
    add_outer(gram, 9 * (L - m) / m, (t, m, 0, 0))
    add_outer(gram, 9 * L * t * (q - t / m), (1, 0, 0, 0))
    h, w, u = t * t, t * q, t * m
    g, j = 10 * k * w - 9 * h, 10 * k * t - 9 * u
    target = [
        [g, j, 0, 0],
        [j, 10 * k * m, 9 * u, 9 * m],
        [0, 9 * u, 9 * h, 9 * t],
        [0, 9 * m, 9 * t, 9],
    ]
    assert gram == target
    assert 10 * k * q - 9 * t == 9 * ((L - m) * q + (m * q - t))


def supporting_plane(d):
    p, gx, gy = corner(d)
    s = Q(2, 9)
    y = max(Q(d[1] - 1, 9), min(Q(d[1], 9), Q(7, 18)))
    z = 1 - s - y
    assert p == 1 / (1 / s + 1 / y + 1 / z)
    assert gx > 0
    assert cap(d) == (10 * p).as_integer_ratio()
    for x, u in product((Q(1, 7), Q(1, 5)), (Q(1, 6), Q(1, 4))):
        assert (p / s) ** 2 * x + (p / y) ** 2 * u + (p / z) ** 2 * (1 - x - u) == p + gx * (
            x - s
        ) + gy * (u - y)
    for endpoint in (Q(d[1] - 1, 9), Q(d[1], 9)):
        assert gy * (endpoint - y) <= 0
    return (p, gx)


def edge(t, v, coeff):
    a, b = cap((2, coeff))
    c, f = cap((4, 5))
    _, deriv = corner((2, coeff))[:2]
    k, l = deriv.as_integer_ratio()
    assert a * c - b * c * t - a * f * v + b * f * t * v == (a - b * t) * (c - f * v)
    assert 9 * l * (a - b * t) - b * k * (10 - 9 * v) == 9 * l * b * (
        Q(a, b) - t - deriv * (Q(10, 9) - v)
    )
    assert 100 - 90 * (t + v) + 81 * t * v == (10 - 9 * t) * (10 - 9 * v)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    # Degree <= 2 in t, <= 3 in m after clearing m, affine in q,k.
    for t, k, m, q in product(map(Q, (1, 2, 3)), (1, 9), map(Q, (1, 2, 3, 4)), (0, 1)):
        sector(t, k, m, q)
    for b in range(2, 6):
        print("degree", (2, b), "optimum and slope", supporting_plane((2, b)))
        for t, v in product((0, 1), repeat=2):
            edge(t, v, b)
    print("Sector and edge identities passed")
