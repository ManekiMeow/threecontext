"""Direct physical vectors for every new entry in joint_quotient."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache

import joint_density
import joint_incidence
import joint_quotient
import joint_spectral
from control import (
    assignment,
    asymmetric_h33,
    h33,
    observe,
    refined_h33,
    second_projections,
)
from control_incidence import assignment_incidence
from control_joint import assignment_joint_density, verify
from control_spectral import spectral_values
from unequal import build


def truth(data, orders, mode):
    """Average over physical permutations directly, including empty classes."""
    G, E = data.G, data.E
    m, L, D = G[-1], data.L, G[-1][-1]
    result = Counter()
    active = defaultdict(set)
    keys = set()

    def label(i, side, ctx):
        d = tuple(len(E[i].intersection(c)) for j, c in enumerate(ctx) if j != side)
        return d if mode == "full" else tuple(min(4, max(2, k)) for k in d)

    def products(ctx, o, count):
        # Denominator D L for coefficients in the f basis.
        membership = defaultdict(list)
        for side, c in enumerate(ctx):
            for i in c:
                d = label(i, side, ctx)
                membership[side, d].append(i)
        vectors = {}
        for u, members in membership.items():
            mass = sum(m[i] for i in members)
            for x, c in enumerate(ctx):
                vectors[u, x] = [
                    (
                        j,
                        10
                        * (L // m[j])
                        * (D * sum(G[j][i] for i in members) - m[j] * mass),
                    )
                    for j in c
                ]

        @cache
        def dot(u, v):
            return Q(
                sum(x * y * G[i][j] for i, x in vectors[u] for j, y in vectors[v]),
                D**3 * L**2 * count,
            )

        for i in membership:
            if i[0] != 0:
                continue
            for j in membership:
                if j[0] != 1:
                    continue
                for k, (x, y) in enumerate(((1, 0), (2, 0), (1, 2))):
                    result["quotient", mode, o, i[1], j[1], k] += (
                        dot((i, x), (j, y)) / 25
                    )
        if o == data.sizes:
            keys.update(membership)
            for u in vectors:
                for v in vectors:
                    result["full", u, v] += dot(u, v)
        dot.cache_clear()

    def nonedges(ctx, o, count):
        A, B, C = ctx

        def project(v, members):
            return [sum(row[j] * v[j] * (L // m[j]) for j in members) for row in G]

        for i in A:
            d = label(i, 0, ctx)
            u = project(G[i], B)
            v = project(G[i], C)
            ab, ac, cb = project(u, A), project(v, A), project(u, C)
            for j in B:
                if j in E[i]:
                    continue
                h = label(j, 1, ctx)
                active[o, d].add(h)
                names = (0, 2, 3, 4, h)
                vals = (
                    v[j] * L,
                    -ab[j],
                    v[j] * L - ac[j],
                    cb[j],
                    Q(m[i] * m[j] * L**2, D),
                )
                unit = Q(100, m[i] * m[j] * L**4 * count)
                for x, left in zip(names, vals):
                    for y, right in zip(names, vals):
                        result["arrow", o, d, x, y] += unit * left * right

    for o, permutations in orders.items():
        for perm in permutations:
            ctx = tuple(data.C[i] for i in perm)
            products(ctx, o, len(permutations))
            nonedges(ctx, o, len(permutations))

    matrices = []
    for (o, d), group in sorted(active.items()):
        if len(group) > 1:
            cols = [0, 2, 3, 4, *sorted(group)]
            matrices.append([[result["arrow", o, d, x, y] for y in cols] for x in cols])
    keep = [k for x in range(3) for k in sorted(u for u in keys if u[0] == x)[:-1]]
    if keep:
        cols = [(k, x) for k in keep for x in range(3)]
        matrices.append([[result["full", i, j] for j in cols] for i in cols])
        matrices.append(
            [
                [(40 if i[1] == j[1] else -20) * result["full", i, j] for j in cols]
                for i in cols
            ]
        )
    return result, matrices


def assignment_quotient(s, data, orders, values, start, mode):
    result, matrices = truth(data, orders, mode)
    for name, i in s.ids.items():
        if name[:2] == ("quotient", mode):
            assert name in result
            q = result[name]
            assert abs(q) <= 1
            q *= values[0]
            assert q.denominator == 1
            values[i] = int(q)
    entries = 0
    for block, expected in zip(s.blocks[start:], matrices, strict=True):
        assert len(block) == len(expected)
        for i, row in enumerate(block):
            for j, form in enumerate(row):
                z = sum(values[k] * x for k, x in form.items())
                assert z == values[0] * expected[i][j], (
                    mode,
                    len(block),
                    i,
                    j,
                    Q(z, values[0]),
                    expected[i][j],
                )
                entries += 1
    print(s.context_sizes, mode, "quotient entries", entries, flush=True)


def check(sizes, gram):
    named, orders, records = observe(sizes, gram)
    data = named.data
    s = build(sizes, records, twice=True, star=True)
    matrices = second_projections(data, orders, s)
    values, _ = assignment(named, orders, s, matrices)
    values = {i: x * data.G[-1][-1] ** 2 for i, x in values.items()}
    joint_density.apply(s)
    joint_spectral.apply(s)
    joint_incidence.apply(s)
    assignment_joint_density(s, data, values)
    values.update(spectral_values(named, orders, s, values[0]))
    assignment_incidence(s, data, values)
    for mode in ("full", "side"):
        start = len(s.blocks)
        joint_quotient.apply(s, mode)
        assignment_quotient(s, data, orders, values, start, mode)
    verify(s, values)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are active.")
    for case in h33, asymmetric_h33, refined_h33:
        check(*case())
