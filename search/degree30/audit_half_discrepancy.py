"""Discrepancy control on H33, its 51-event refinement and a formal complex Gram."""

from fractions import Fraction as Q
from itertools import permutations

from audit_h33 import Data, h33, refined_h33
from audit_minimum import CONTEXTS, E, R


def audit(contexts, edges, G, physical):
    n = sum(map(len, contexts))
    scale = sum(G[i][i] for i in contexts[0])
    Y = [[Q(g, scale) for g in row] for row in G]
    p = [Y[i][i] for i in range(n)]

    def mass(S):
        return sum(p[i] for i in S)

    count = 0

    for A, B, C in permutations(map(set, contexts)):
        for x in A:
            U, V = B & edges[x], C & edges[x]
            u, v = mass(U), mass(V)
            D = 1 - 9 * p[x] - (v - 3 * p[x]) ** 2 / (v - p[x])
            T = {y for y in A - {x} if not V & edges[y]}
            Z = {y for y in T if not U & edges[y]}
            for J in [C - V, T, T - Z]:
                r = {y: 2 * sum(Y[y][i] for i in U | V) - p[y] - 3 * Y[y][x] for y in J}
                if physical:
                    assert sum(r[y] ** 2 / p[y] for y in J) <= D
                    if J == T - Z:
                        assert sum(r[y] ** 2 / p[y] for y in J) + mass(Z) <= D
                if J == C - V:
                    assert sum(r.values()) == 2 * u + v - 1
                for H, s in [(U, 1), (B - U, -1)]:
                    a = {y: Q(2, 5) if len(edges[y] & H) <= 1 else Q(-3, 10) for y in J}
                    ell = Q(-3, 50)
                    beta = len(H) - 9 * mass(H)
                    left = right = 0
                    for y in J:
                        common = H & edges[y]
                        M = 9 * mass(common)
                        z = 3 * sum(Y[y][h] - 3 * p[h] * p[y] for h in common)
                        assert z == p[y] * (Q(3, 2) - M) + s * Q(3, 2) * r[y]
                        bracket = 3 * a[y] - (2 * a[y] + a[y] ** 2 - 2 * ell * a[y]) * M
                        if physical:
                            assert bracket >= Q(".192") - (Q(".546") * beta if len(common) > 1 else 0)
                        left += p[y] * bracket
                        right -= 3 * s * a[y] * r[y]
                    right += beta + 9 * mass(H) * ell**2
                    gap = 0
                    if physical and 9 * p[x] == 1:
                        assert len(H) >= (3 if s == 1 else 6) + 1
                        assert sum(9 * p[h] < 1 for h in H) >= 2
                        for y in J:
                            assert any(9 * p[h] < 1 for h in H & edges[y])
                    for h in H:
                        neighbors = edges[h] & J
                        b = sum(a[y] * p[y] for y in neighbors)
                        norm = sum(a[y] ** 2 * p[y] for y in neighbors) - 2 * ell * b + ell**2
                        cross = sum(a[y] * (Y[y][h] - 3 * p[y] * p[h]) for y in neighbors)
                        gap += 1 - 9 * p[h] + 9 * p[h] * norm - 6 * cross
                    assert right - left == gap
                    if physical:
                        assert gap >= 0
                    count += 1
    print(n, count, "signed discrepancy tests, physical", physical)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    for f in (h33, refined_h33):
        sizes, G = f()
        data = Data(sizes, G)
        audit(data.C, data.E, G, True)
    audit(CONTEXTS, E, R, False)
