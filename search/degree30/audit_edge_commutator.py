"""Recompute the commutator blocks on real H33 and formal complex data.

The latter have an indefinite Hermitian form. They test exact entry identities
and symmetry reductions only. The positive controls check every PSD block.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations
from math import lcm

from audit_h33 import Data, h33, psd_rank, refined_h33
from audit_minimum import CONTEXTS, E, I, R
from audit_twice import Geometry
from edge_commutator import build
from model import System


def audit(contexts, edges, real, imag, physical):
    n = sum(map(len, contexts))
    mass = [real[i][i] for i in range(n)]
    scale = sum(mass[i] for i in contexts[0])
    geo = Geometry(real, imag, edges, contexts, scale * lcm(*mass) ** 2)
    # Use Gaussian-rational coefficients to allow a third projection.
    geo.L = geo.L**2
    raw = defaultdict(Counter)
    truth = defaultdict(Counter)
    values = Counter()
    pairs = set()

    def minus(a):
        return [(i, -x, -y) for i, x, y in a]

    for A, B, C in permutations(contexts):
        for i in A:
            d = tuple(len(edges[i].intersection(Y)) for Y in (B, C))
            p = F(mass[i], scale)

            def gram(left, right, i=i):
                return F(geo.inner(left, right), 2 * n * mass[i] * geo.L**4)

            def record(key, cols):
                for a, x in enumerate(cols):
                    for b, y in enumerate(cols):
                        truth[key][a, b] += gram(x, y)

            g = geo.vector([i])
            state = [(j, p * x, p * y) for j, x, y in geo.vector(A)]
            u, v = (geo.project(g, Y) for Y in (B, C))
            z, w = geo.project(u, C), geo.project(v, B)
            au, av = geo.project(u, A), geo.project(v, A)
            U, V = u + minus(au), v + minus(av)
            a, b = gram(au, z), gram(au, w)
            values["four", "comm_uz", d] += a
            values["four", "comm_uw", d] += b
            for k, value in enumerate(
                [
                    F(1, 2 * n),
                    p / (2 * n),
                    gram(u, u),
                    gram(au, au),
                    gram(au, av),
                    gram(z, z),
                    gram(z, w),
                    4 * (a + b),
                ]
            ):
                raw[d][k] += value
            if d <= d[::-1]:
                H = (set(B) | set(C)) & edges[i]

                def rem(x, H=H):
                    # H is orthonormal by triangle freedom.
                    return x + minus(geo.project(x, H))

                record(("rem", d), [rem(x) for x in [g, state, U, V, z, w]])

            def outside(x, B=B):
                return x + minus(geo.project(x, B))

            record(("outside", d), [outside(x) for x in [g, v, U, V, z]])
            record(
                ("nonedge", d),
                [geo.project(x, set(B) - edges[i]) for x in [w, state, U, V, z]],
            )
            for y in B:
                if y not in edges[i]:
                    continue
                h = tuple(len(edges[y].intersection(X)) for X in (A, C))
                if d <= h:
                    pairs.add((d, h))
                    record(
                        ("edge", d, h),
                        [geo.project(x, [y]) for x in [g, state, U, V, z]],
                    )

    s = System()
    data = {
        d: tuple(10 * value * s.one for _, value in sorted(line.items()))
        for d, line in sorted(raw.items())
    }
    pairdata = {
        (d, h): tuple(
            10 * truth["edge", d, h][ij] * s.one for ij in ((0, 0), (0, 1), (1, 1))
        )
        for d, h in sorted(pairs)
    }
    build(s, data, pairdata)
    ans = {0: 1}
    for key, idx in s.ids.items():
        if not idx:
            continue
        if key[1] == "edge_comm":
            _, _, d, h, i, j = key
            ans[idx] = truth["edge", d, h][i, j]
        elif key[1] == "nonedge_comm":
            _, _, d, i, j = key
            ans[idx] = truth["nonedge", d][i, j]
        else:
            ans[idx] = values[key]
        if physical:
            assert abs(ans[idx]) <= 1

    def val(form):
        return sum(c * ans[k] for k, c in form.items())

    for i, eq in enumerate(s.eq):
        assert val(eq) == 0, (i, val(eq))
    keys = [("edge", d, h) for d, h in sorted(pairs)]
    for d in data:
        if d <= d[::-1]:
            keys.append(("rem", d))
        keys.extend([("nonedge", d), ("outside", d)])
    for key, g in zip(keys, s.blocks, strict=True):
        M = [[val(x) for x in line] for line in g]
        for i, row in enumerate(M):
            for j, x in enumerate(row):
                assert x == 10 * truth[key][i, j], (key, i, j, x, 10 * truth[key][i, j])
        if physical:
            den = lcm(*(x.denominator for line in M for x in line))
            psd_rank([[int(x * den) for x in row] for row in M])
    print(
        n,
        "events,",
        len(keys),
        "blocks,",
        len(s.eq),
        "equalities, PSD checked",
        physical,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    for f in (h33, refined_h33):
        sizes, G = f()
        T = Data(sizes, G)
        audit(T.C, T.E, G, [[0] * len(G) for _ in G], True)
    audit(CONTEXTS, E, R, I, False)
