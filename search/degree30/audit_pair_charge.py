"""Independent exact controls of both charge inequalities on H33 and its refinement."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations
from math import lcm

from audit_h33 import Data, h33, psd_rank, refined_h33
from model import System

from pair_charge import grouped, profile, link_sign


def audit(sizes, G):
    data = Data(sizes, G)
    n = len(G)
    m = [G[i][i] for i in range(n)]
    D = sum(m[i] for i in data.C[0])
    p = [F(v, D) for v in m]
    eta = F(1, 2 * n)
    rows = defaultdict(Counter)
    weights = defaultdict(Counter)

    def act(a, w):
        return [sum(F(G[i][k], m[k]) * w[k] for k in a if G[i][k]) for i in range(n)]

    def defect(w):
        a, b, c = (act(Y, w) for Y in data.C)
        return [2 * (x + y + z) - 3 * r for x, y, z, r in zip(a, b, c, w)]

    for A, B, C in permutations(data.C):
        for i in A:
            d = tuple(len(data.E[i].intersection(Y)) for Y in (B, C))
            g = G[i]
            u, v = act(B, g), act(C, g)
            au, av = act(A, u), act(A, v)
            z, w = act(C, u), act(B, v)
            S = defect(g)
            H = defect(S)
            for j in B:
                s = p[i] * m[j]
                q, r = u[i] / m[i], v[i] / m[i]
                edge = j in data.E[i]
                col = (g[j] if edge else w[j], s, u[j] - au[j], v[j] - av[j], z[j])
                Y, t, U, V, Z = col
                R = (0 if edge else -Y) + 3 * t + 2 * U + 2 * V - 2 * Z
                T = (Y if edge else 0) - 3 * t - 2 * U + 2 * Z
                L = (0 if edge else 3 * Y) - 3 * t - 2 * V
                assert R + T + L == S[j] - 3 * s
                assert -R + T + L == H[j] - 9 * s
                key = ("group", d, edge)
                for k, x in enumerate((1, p[i], q, r)):
                    weights[key][k] += eta * 100 * (1 - 9 * p[j]) * x
                keys = [key]
                if edge:
                    h = tuple(len(data.E[j].intersection(Y)) for Y in (A, C))
                    if d <= h:
                        key = ("profile", d, h)
                        keys.append(key)
                        for k, x in enumerate((1, 10 * p[i], 10 * p[j], 100 * p[i] * p[j])):
                            weights[key][k] += eta * x / 10
                for a, x in enumerate(col):
                    for b, y in enumerate(col):
                        for key in keys:
                            rows[key][a, b] += eta * 10 * x * y / (m[i] * m[j])
    s = System()
    tables, profiles, values = {}, [], Counter()

    class Edge:
        edges = True

        def __init__(self, d, h, mass, a, b):
            self.key = d, h
            self.r = mass
            self.g = [[], [None, a], [None, None, b]]

        def degree(self, i=0):
            return self.key[i]

    for key in rows:
        g = [[rows[key][i, j] * s.one for j in range(5)] for i in range(5)]
        args = [weights[key][i] * s.one for i in range(4)]
        if key[0] == "profile":
            profile(s, g, *args)
            _, d, h = key
            tables[d, h] = g
            profiles.append(Edge(d, h, *args[:3]))
            # On the controls S^3=S, so S|S| is just S.
            for k, row in enumerate(((1, -3), (1, -9, -4, -4, 4), (1, -3))):
                v = sum(
                    x * y * rows[key][i, j]
                    for i, x in enumerate(row)
                    for j, y in enumerate((1, -3))
                )
                values["four", "radial", (d, h), k] = v / 10

        else:
            grouped(s, g, *args, key[2])
            if key[2]:
                d = key[1]
                for k, row in zip((1, 2, 5), ((1, -3), (1, -9, -4, -4, 4), (1, -3))):
                    v = sum(
                        x * y * rows[key][i, j]
                        for i, x in enumerate(row)
                        for j, y in enumerate((1, -3))
                    )
                    values["four", "sgn_pair", d, "edge", k, 5] = v / 10
    s.rows = lambda dest: profiles
    link_sign(s, tables)
    ans = {i: values[key] if i else F(1) for key, i in s.ids.items()}

    def val(f):
        return sum(x * ans[i] for i, x in f.items())

    for f in s.eq:
        assert val(f) == 0
    for f in s.pos:
        assert val(f) >= 0
    for g in s.blocks:
        M = [[val(x) for x in line] for line in g]
        den = lcm(*(x.denominator for line in M for x in line))
        psd_rank([[int(x * den) for x in line] for line in M])
    print(sizes, "scalar tests", len(s.pos), "blocks", len(s.blocks))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    audit(*h33())
    audit(*refined_h33())
