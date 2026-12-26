"""Audit the noncommuting products on H33, refined H33, and complex data."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations
from math import lcm

import edge_commutator
from audit_h33 import Data, h33, psd_rank, refined_h33
from audit_minimum import CONTEXTS, E, I, R
from audit_twice import Geometry
from model import System
from rootwords import build, link, words


def check(contexts, edges, real, imag, physical):
    n = sum(map(len, contexts))
    radius = max(map(len, contexts))
    mass = [real[i][i] for i in range(n)]
    scale = sum(mass[i] for i in contexts[0])
    geo = Geometry(real, imag, edges, contexts, scale * lcm(*mass) ** 2)
    geo.L = geo.L**3
    truth = Counter()
    expect = Counter()
    tags = defaultdict(lambda: defaultdict(Counter))
    data = defaultdict(Counter)
    stack = defaultdict(Counter)
    pairs = set()
    for A, B, C in permutations(contexts):
        names = dict(zip("abc", [A, B, C]))
        for i in A:
            d = tuple(len(edges[i] & set(Y)) for Y in (B, C))
            p = F(mass[i], scale)

            def gram(u, v, i=i):
                return F(geo.inner(u, v), 2 * n * mass[i] * geo.L**4)

            g = geo.vector([i])

            @lru_cache(None)
            def col(w, g=g, names=names):
                if not w:
                    return g
                return geo.project(col(w[1:]), names[w[0]])

            for w in words(6):
                expect[d, w] += gram(g, col(w))
            b, c, ab, ac, z, v = [col(w) for w in ("b", "c", "ab", "ac", "cb", "bc")]
            q = gram(b, b)
            k = q + 4 * (gram(ab, z) + gram(ab, v)) - 9 * p / (2 * n)
            norm = (
                gram(g, g)
                + 16
                * (
                    gram(col("acb"), col("acb"))
                    + gram(col("abc"), col("abc"))
                    + 2 * gram(col("abc"), col("acb"))
                )
                - 81 * gram(g, g) * p
            )
            values = [
                q,
                10 * p * q,
                F(1, 2 * n),
                10 * p / (2 * n),
                gram(ab, ab),
                gram(ab, ac),
                k - (1 - 9 * p) * q,
                norm - (1 - 9 * p) ** 2 / (2 * n),
            ]
            for j, u in enumerate(values):
                data[d][j] += u
            truth["four", "diag", d] += q * q * (2 * n)
            truth["four", "C", d] += gram(z, z)
            truth["four", "qm", d, 1] += (
                10 * sum(F(mass[j], scale) for j in B if j in edges[i]) * q / 8
            )
            if d <= d[::-1]:
                truth["four", "X", d] += gram(z, v)
                truth["d19", "half_second", d] += 50 * p * p / (2 * n)
                truth["four", "diag_mix", d] += q * gram(c, c) * (2 * n)
                for j in A:
                    if i == j:
                        continue
                    tag = tuple(
                        min(2, len(edges[i] & edges[j] & set(y))) for y in (B, C)
                    )
                    y = geo.vector([j])
                    for r, a in enumerate((b, c, z, v)):
                        tags[d][tag][r] += 10 * p * gram(a, y)
                    tags[d][tag][4] += 100 * p * F(mass[j], scale) / (2 * n)

            def difference(a, b):
                return a + [(j, -x, -y) for j, x, y in b]

            U, V = difference(b, ab), difference(c, ac)
            state = [(j, p * x, p * y) for j, x, y in geo.vector(A)]
            truth["four", "comm_uz", d] += gram(ab, z)
            truth["four", "comm_uw", d] += gram(ab, v)

            def record(key, vectors, Y):
                cols = [geo.project(x, Y) for x in vectors]
                for r, x in enumerate(cols):
                    for t, y in enumerate(cols):
                        stack[key][r, t] += gram(x, y)

            record(("nonedge_comm", d), [v, state, U, V, z], set(B) - edges[i])
            for j in set(B) & edges[i]:
                h = tuple(len(edges[j] & set(Y)) for Y in (A, C))
                if d <= h:
                    pairs.add((d, h))
                    record(("edge_comm", d, h), [g, state, U, V, z], [j])
    s = System()
    table = [{d: row[j] * s.one for d, row in data.items()} for j in range(8)]
    grouped = {
        d: {key: [a[j] * s.one for j in range(5)] for key, a in row.items()}
        for d, row in tags.items()
    }
    w = build(s, table, grouped, dim=not physical, max_size=radius)
    ang = {}
    for d, a in data.items():
        scores = [
            10 * a[2],
            a[3],
            10 * a[0],
            10 * a[4],
            10 * a[5],
            10 * truth["four", "C", d],
            10 * truth["four", "X", min(d, d[::-1])],
            10 * a[6] - 9 * a[1] + 9 * a[3],
        ]
        ang[d] = tuple(x * s.one for x in scores)
    z = {
        (d, h): tuple(
            10 * stack["edge_comm", d, h][ij] * s.one for ij in ((0, 0), (0, 1), (1, 1))
        )
        for d, h in sorted(pairs)
    }
    link(s, w, *edge_commutator.build(s, ang, z))
    vals = {0: 1}
    for key, idx in s.ids.items():
        if not idx:
            continue
        if key[1] == "word":
            vals[idx] = expect[key[2:]]
        elif key[1] in ("edge_comm", "nonedge_comm"):
            vals[idx] = stack[key[1:-2]][key[-2:]]
        else:
            vals[idx] = truth[key]
        if physical:
            assert abs(vals[idx]) <= 1

    def val(form):
        return sum(c * vals[k] for k, c in form.items())

    for i, eq in enumerate(s.eq):
        assert val(eq) == 0, (i, val(eq))
    for (d, u), v in expect.items():
        assert val(w(d, u)) == v, (d, u, v, val(w(d, u)))
    if physical:
        for i, f in enumerate(s.pos):
            assert val(f) >= 0, (i, val(f))
        for b in s.blocks:
            M = [[val(x) for x in row] for row in b]
            den = lcm(*(x.denominator for line in M for x in line))
            psd_rank([[int(x * den) for x in row] for row in M])
    print(
        n,
        "events,",
        len(expect),
        "words by degree,",
        len(s.eq),
        "equations, PSD checked",
        physical,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for f in (h33, refined_h33):
        sizes, G = f()
        T = Data(sizes, G)
        check(T.C, T.E, G, [[0] * len(G) for _ in G], True)
    check(CONTEXTS, E, R, I, False)
