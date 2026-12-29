"""Exact pointwise controls for the frame cuts, with no numerical libraries.

The H33 test uses observed masses and checks its own spectral bound.
It does not apply the ten-event deficit or dimension-19 restrictions.
"""

from fractions import Fraction as F
from math import lcm

from audit_h33 import Data, h33, psd_rank
from d19 import cap, apply
from projections import Projected
from spectral import _cap


def psd(M):
    den = lcm(*(x.denominator for row in M for x in row))
    psd_rank([[int(x * den) for x in row] for row in M])


def tangents():
    # Coordinates in units of 1/9. Check both gradient signs, both caps,
    # and the edge slope actually inserted by d19.apply.
    points = {
        (2, 2): (2, 2),
        (2, 3): (2, 3),
        (2, 4): (2, F(7, 2)),
        (2, 5): (2, 4),
        (3, 5): (F(5, 2), 4),
        (4, 5): (3, 4),
        (2, 6): (2, 5),
        (3, 6): (2, 5),
    }
    for d, (x, y) in points.items():
        a, b, c = F(x, 9), F(y, 9), F(9 - x - y, 9)
        p = 1 / (1 / a + 1 / b + 1 / c)
        weights = [p / a, p / b, p / c]
        assert sum(weights) == 1
        assert sum(m * w * w for m, w in zip((a, b, c), weights)) == p
        assert F(*cap(d, True)) == F(*cap(d[::-1], True)) == 10 * p
        assert 10 * p <= F(*cap(d)) <= 10 * F(*_cap(d))
        for k, m in zip(d, (a, b)):
            slope = p * p * (m**-2 - c**-2)
            assert k - 1 <= 9 * m <= k
            assert not slope or 9 * m == k - int(slope < 0)
        if d[0] != 2 or d[1] > 5:
            continue
        # A formal edge against a (3,3) partner and its reversed copy.
        s = Projected()
        counts = ((0, 2, 0), (1, 0, 0), (d[1], 3, 0))
        s.profile((0, 1), ((0, 1),), counts)
        s.edge_energies()
        apply(s, dimension19=False, enhanced=True)
        (edge,) = s.rows(1, d)
        rev = edge.renamed(True, False)
        (e,) = s.energy[edge.counts]
        (f,) = s.energy[rev.counts]
        z = s.ids["d19", "square", (d, (3, 3))]
        (row,) = [r for r in s.pos if r.get(e, 0) < 0 and r.get(f, 0) > 0]
        slope = p * p * (a**-2 - c**-2)
        assert F(row[f], -row[e]) == slope
        assert F(row[z], -row[e]) == 10 * p - F(10, 9) * slope
    print("8 tangents and 4 encoded edge slopes verified")


def pointwise():
    sizes, G = h33()
    data = Data(sizes, G)
    D = data.G[-1][-1]
    p = [F(row[i], D) for i, row in enumerate(G)]
    t = [10 * x for x in p]
    # Check F <= 2I + |psi><psi| directly in the spanning event vectors.
    psd(
        [
            [
                2 * G[i][j]
                + D * p[i] * p[j]
                - sum(F(G[i][k] * G[k][j], G[k][k]) for k in range(len(G)))
                for j in range(len(G))
            ]
            for i in range(len(G))
        ]
    )
    edges = 0
    for i, N in enumerate(data.E):
        B, C = (X for X in data.C if i not in X)
        v = t[i]
        a = F(10, 9)
        assert 0 < v <= a
        z = {j: F(G[i][j] ** 2, G[i][i] * G[j][j]) for j in N}
        for j in N:
            u, x = v * t[j], F(10 * G[i][j], D)
            assert v * z[j] <= a * z[j] and u <= a * t[j]
            assert u - a * (v + t[j]) + a * a >= 0
            psd([[z[j], x], [x, u]])
            edges += 1
        sectors = [
            (
                sum(t[j] for j in N.intersection(X)),
                sum(z[j] for j in N.intersection(X)),
                a * len(N.intersection(X)),
            )
            for X in (B, C)
        ]
        (m, q, _), (n, r, _) = sectors
        # Use the universal cap 10 for the complementary mass.
        sectors.append((10 - m - n, 1 - q - r, 10))
        psd([[1 - q - r, v], [v, v * (10 - m - n)]])
        for M, Q, L in sectors:
            assert 0 <= M <= L and Q * M >= v
            assert a * (L * Q - v) >= L * v * Q - v * v
            psd(
                [
                    [L * v * Q - v * v, (L - M) * v, 0, 0],
                    [(L - M) * v, L * M, M * v, M],
                    [0, M * v, v * v, v],
                    [0, M, v, 1],
                ]
            )
        psd(
            [
                [v * v, v * q, v * r, v * (1 - q - r)],
                [v * q, q, 0, 0],
                [v * r, 0, r, 0],
                [v * (1 - q - r), 0, 0, 1 - q - r],
            ]
        )

        # Schur complement in the spectral argument, at K=2 and c=p_i.
        U = [data.vec([i]), data.vec(B, i), data.vec(C, i)]
        gram = [[F(data.x(x, y), data.unit) for y in U] for x in U]
        u, w = v * q, v * r
        assert gram == [[v, u, w], [u, u, 0], [w, 0, w]]
        P = [[u + w, u, w], [u, u, 0], [w, 0, w]]
        full = [[F(data.x(x, data.vec([j])), data.unit) for x in U] for j in range(len(t))]
        cols = [
            [0, 0, c[2]] if j in B else [0, c[1], 0] if j in C else c for j, c in enumerate(full)
        ]

        def entry(k, l, C):
            return sum(c[k] * c[l] / mass for c, mass in zip(C, t))

        assert all(
            P[k][l] + entry(k, l, cols) == entry(k, l, full) for k in range(3) for l in range(3)
        )
        psd(
            [
                [2 * gram[k][l] + v * p[i] - P[k][l] - entry(k, l, cols) for k in range(3)]
                for l in range(3)
            ]
        )
    print("H33:", len(t), "roots,", edges, "directed edges verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    tangents()
    pointwise()
