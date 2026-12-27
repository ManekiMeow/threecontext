"""Exact coefficients of the projection test, plus optional H33 controls."""

from fractions import Fraction as Q
from itertools import permutations
from math import lcm
import sys

CASES = [
    (2, Q(1, 3), Q(27, 125)),
    (3, Q(2, 5), Q(225, 722)),
    (4, Q(1, 2), Q(32, 81)),
    (5, Q(3, 5), Q(2375, 5103)),
    (6, Q(2, 3), Q(189, 361)),
]


def coefficients(m, t):
    D = 2 + (m - 2) * t
    b = (m - 1) * t**2
    H = t * (3 + 2 * (m - 2) * t - b)
    return D, b, H


def check():
    for m, t, cap in CASES:
        D, b, H = coefficients(m, t)
        assert 0 < H < 9 * D - 4 * b
        assert m * D / (9 * D + (m - 1) * (H - 4 * t**2)) == cap
        assert D - (m - 1) * t == 2 - t > 0
        for diagonal in (True, False):
            x = 0 if diagonal else t
            # Matrices constant on and off the diagonal.
            l = D * int(diagonal) - x
            lx = (D - t * (m - 2)) * x - b * int(diagonal)
            lx2 = 2 * b * int(diagonal) + (2 * (m - 2) * t - b) * x
            for w, z, p in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, 0)):
                w0 = 1 - 9 * p if diagonal else w
                u = z - p
                c = Q(w0 + 4 * u - int(diagonal) + p, 2)
                value = l * w0 + lx * c + lx2 * u
                wanted = D * w0 + 4 * b * p if diagonal else (t + H) * z - H * p
                assert value == wanted, (m, diagonal, w, z, p, value, wanted)
    assert CASES[-1][-1] < Q(5, 9)
    assert 2 - 9 * CASES[0][-1] == Q(7, 125)
    q = Q(10, 3)
    overlap = (3 + (1 - q) / 3) / 2
    shared = overlap / q**2
    private_amp = 3 + (1 - q / 2) / 3
    private = (1 - shared * q) / private_amp
    assert (shared, private, 1 - shared - 2 * private) == (Q(1, 10), Q(6, 25), Q(21, 50))
    assert private > Q(2, 9) and 1 - shared - 2 * private > Q(3, 9)


def inverse(matrix):
    n = len(matrix)
    a = [row + [Q(i == j) for j in range(n)] for i, row in enumerate(matrix)]
    for i in range(n):
        diag = a[i][i]
        assert diag > 0
        a[i] = [x / diag for x in a[i]]
        for j in range(n):
            if i != j:
                c = a[j][i]
                a[j] = [x - c * y for x, y in zip(a[j], a[i])]
    return [row[n:] for row in a]


def general(A, B, data, z, p, psd_rank):
    # Test (2a) after multiplying row and column i by s_i. Use nonconstant
    # correlations, both unrestricted and supported on missing pairs.
    A = list(A)
    m = len(A)
    for missing in (False, True):
        K = [
            [
                (
                    Q(1)
                    if i == j
                    else (
                        Q(0)
                        if missing and (data.E[i] & data.E[j] & set(B))
                        else Q((i + j) % 5 - 2, 2 * m)
                    )
                )
                for j in A
            ]
            for i in A
        ]
        T = inverse(K)
        M = []
        for u, i in enumerate(A):
            row = []
            for v, j in enumerate(A):
                t = T[u][v] * (int(i == j) * p[i] - p[i] * p[j])
                t += 4 * K[u][v] * (z[i, j] - p[i] * p[j])
                if i == j:
                    t -= 4 * (z[i, i] + p[i] ** 2)
                if missing:
                    # Congruence of (2b) by diag(p).
                    assert (
                        t
                        == int(i == j) * T[u][u] * p[i]
                        - (T[u][v] + 4 * K[u][v] + 4 * int(i == j)) * p[i] * p[j]
                    )
                row.append(t)
            M.append(row)
        den = lcm(*(v.denominator for row in M for v in row))
        psd_rank([[int(v * den) for v in row] for row in M])


def audit_controls():
    from audit_h33 import Data, h33, psd_rank, refined_h33

    for make in (h33, refined_h33):
        sizes, G = make()
        data = Data(sizes, G)
        scale = sum(G[i][i] for i in data.C[0])
        p = [Q(row[i], scale) for i, row in enumerate(G)]
        for A, B, _ in permutations(data.C):
            z = {
                (i, j): sum(Q(G[i][h] * G[h][j], scale * G[h][h]) for h in B) for i in A for j in A
            }
            general(A, B, data, z, p, psd_rank)
            for t in (Q(1, 3), Q(1), Q(7, 4)):
                D, b, H = coefficients(len(A), t)
                M = [
                    [
                        (
                            (t + H) * z[i, j] - H * p[i] * p[j]
                            if i != j
                            else (D * (1 - 9 * p[i]) + 4 * b * p[i]) * p[i]
                        )
                        for j in A
                    ]
                    for i in A
                ]
                r = lcm(*(x.denominator for row in M for x in row))
                psd_rank([[int(r * x) for x in row] for row in M])
                for i in A:
                    for j in A:
                        if i == j:
                            continue
                        x = (4 * t - t**3) * z[i, j] - (3 * t - t**3) * p[i] * p[j]
                        di = p[i] * (1 - 9 * p[i] + 2 * t**2 * p[i])
                        dj = p[j] * (1 - 9 * p[j] + 2 * t**2 * p[j])
                        assert x**2 <= 4 * di * dj
        print(sum(sizes), "rays, all six orderings passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    check()
    if "--controls" in sys.argv:
        audit_controls()
    print("All missing-projection checks passed")
