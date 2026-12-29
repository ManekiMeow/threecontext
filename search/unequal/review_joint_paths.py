"""Direct complex controls for the two-edge identities, amplitude and path Grams.

The indefinite (10,10,11) input checks the entries as exact identities only.
"""

from collections import defaultdict
from itertools import combinations

import joint_triples
import joint_triples_amplitude
import joint_triples_cycles
import joint_triples_outside
import joint_triples_paths
import joint_triples_stars
from review_joint import N, P, Q, Vec, degree, f, ip, orders, p, psi, sumf
from review_joint_columns import Audit, accum, gram


def projected(d, order):
    labels, tags, low, M = joint_triples_amplitude.matrix(d.s, order)
    out = defaultdict(Q)
    for A, B, C in orders[order]:
        for i in B:
            k = len(N[i] & C)
            slots = []
            for v in C - N[i]:
                rows = [sumf(j for j in N[i] & N[v] & A if degree(j, B, C) == h) for h in labels]
                cols = [P([i], u) for u in rows]
                # The first columns count the same neighbors at the fixed center.
                counts = [sum(degree(j, B, C) == h for j in N[i] & N[v] & A) for h in labels]
                tag = [int(degree(i, A, C) == h) for h in tags]
                slots.append([f[i].scale(t) for t in counts] + cols + [f[i].scale(t) for t in tag])
            slots.extend([[Vec()] * len(M) for _ in range(k - low)])
            assert len(slots) == len(C) - low
            for x, y in combinations(slots, 2):
                vecs = {j: u - v for j, (u, v) in enumerate(zip(x, y, strict=True)) if u != v}
                accum(out, gram(vecs), Q(10, len(orders[order])))
    d.compare("amplitude", range(len(M)), M, out)


def paths(d, order):
    groups, M = joint_triples_paths.matrix(d.s, order)
    out = defaultdict(Q)
    for A, B, C in orders[order]:
        for i in A:
            vecs = [psi, f[i], P(B, f[i]), P(C, f[i]), P(C, sumf(N[i] & B)), P(B, sumf(N[i] & C))]
            sides = ((B, C), (C, B))
            for X, Y in sides:
                for T in (A, Y):
                    vecs.append(sumf(z for z in T for j in N[i] & N[z] & X))
            for side, h in groups:
                X, Y = sides[side]
                selected = {j for j in N[i] & X if tuple(int(k >= 4) for k in degree(j, A, Y)) == h}
                vecs.extend([psi.scale(len(selected)), sumf(selected)])
            accum(out, gram(dict(enumerate(vecs))), Q(10, len(orders[order])))
    d.compare("paths", range(len(M)), M, out)


def star(d):
    for (order, h, key, kind), left, right in joint_triples_stars.sides(d.s):
        value = Q(0)
        for A, B, C, i in d.roots[order, h]:
            u = sumf(B & N[i])
            v = sumf(C & N[i])
            w = P(C, f[i])
            scalar = {1: ip(u, u), 2: ip(v, v), "projected": ip(w, w)}
            vecs = {"SB": u, "SC": v, "PC": w}
            for j in N[i] & B:
                for k in N[j] & ((A - {i}) if kind == "ABA" else C):
                    value += scalar[key] if key in scalar else ip(vecs[key], f[k])
        value *= Q(10, len(orders[order]) * order[0])
        d.check("star", left, value)
        d.check("star", right, value)


def score(B, C, y, z, restrict):
    a, b = (N[u] & C for u in (y, z))
    r, s = (len(N[u] & B) == 3 or not restrict for u in (y, z))
    y_in, z_in = (r and len(a) == 4), (s and len(b) == 4)
    h = len(a & b)
    if y_in and z_in:
        return (-2, -2, 1, 4, 4)[h]
    if y_in or z_in:
        m = len(b if y_in else a)
        return 2 if 2 * h > m else 1 if 2 * h == m else 0
    return 0


def lists(d):
    def deficit(S):
        return sum(10 - 90 * p[y] for y in S)

    for o, x in joint_triples_cycles.rows(d.s):
        value = Q(0)
        for A, B, C in orders[o]:
            for y, z in combinations(A, 2):
                for i, j in combinations(N[y] & N[z] & B, 2):
                    value += deficit(C - N[y] - N[z] - N[i] - N[j])
        d.check("cycle", x, value / len(orders[o]))
    for (o, restrict, n, m), (r, t, u) in zip(
        joint_triples.rows(d.s), joint_triples_outside.rows(d.s), strict=True
    ):
        assert (r, t) == (o, restrict)
        count = mass = outside = Q(0)
        for A, B, C in orders[o]:
            for i in B:
                neighbors = N[i] & A
                assert len(neighbors) >= 3 and len(N[i] & C) >= 3
                rows = [(y, z, score(B, C, y, z, restrict)) for y, z in combinations(neighbors, 2)]
                s = sum(h for _, _, h in rows)
                assert s >= 0
                count += s
                mass += s * deficit([i])
                for v in C:
                    w = sum(h for y, z, h in rows if v not in N[y] and v not in N[z])
                    assert w >= 0
                    outside += w * deficit([v])
        for item, expected in [(n, count), (m, mass), (u, outside)]:
            d.check("scores", item, expected / len(orders[o]))


def run():
    if not __debug__:
        raise RuntimeError("Assertions required")
    d = Audit()
    d.run()
    star(d)
    lists(d)
    for order in orders:
        projected(d, order)
        paths(d, order)
    print({k: d.tests[k] for k in ("amplitude", "paths", "star", "cycle", "scores")})


if __name__ == "__main__":
    run()
