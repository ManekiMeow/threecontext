"""Event-level exact checks of weighted path counts. Run with assertions enabled."""

from collections import defaultdict
from fractions import Fraction as Q
from math import lcm

import joint_density
import joint_residual
import joint_scatter
import joint_swapped
import unequal
from control import (
    assignment,
    asymmetric_h33,
    h33,
    observe,
    refined_h33,
    second_projections,
)
from control_residual import physical as residual
from control_swapped import direct


def physical(data, orders):
    G, E = data.G, data.E
    D = G[-1][-1]
    result = defaultdict(lambda: [0] * 7)
    for o, perms in orders.items():
        for perm in perms:
            A, B, C = [set(data.C[i]) for i in perm]
            for x in A:
                for dest, partners in [(0, A - {x}), (1, C)]:
                    weight = Q(1, len(perms) * len(A) * len(partners))
                    for y in partners:
                        if y in E[x]:
                            continue
                        if dest:
                            d = (len(E[x] & C), len(E[x] & B))
                            e = (0, len(E[y] & B))
                            h = (len(E[x] & E[y] & B),)
                        else:
                            d = tuple(len(E[x] & T) for T in (B, C))
                            e = tuple(len(E[y] & T) for T in (B, C))
                            h = tuple(len(E[x] & E[y] & T) for T in (B, C))
                        key = e, h, tuple(min(4, max(3, i)) for i in d)
                        for hit in [True, False]:
                            L = [j for j in B & E[y] if (j in E[x]) == hit]
                            if not L:
                                continue
                            row = result[o, dest, key, hit]
                            Z = sum(Q(G[y][j] ** 2, G[y][y] * G[j][j]) for j in L)
                            W = Q(10 * sum(G[y][j] for j in L) ** 2, D * G[y][y])
                            energy = Q(10 * sum(G[y][j] ** 2 for j in L), D * G[y][y])
                            mass = Q(10 * sum(G[j][j] for j in L), D)
                            t = Q(10 * G[y][y], D)
                            for i, u in enumerate([1, t, t * Z, mass, W, energy, Z]):
                                row[i] += weight * u
    return result


def check(sizes, gram):
    named, orders, records = observe(sizes, gram)
    s = unequal.build(sizes, records=records, twice=True, star=True)
    data = named.data
    values, _ = assignment(named, orders, s, second_projections(data, orders, s))
    first = len(s.ids)
    joint_swapped.swapped(s)
    for v in s.views.values():
        for p in v.rows(1):
            if p.edges:
                joint_density.square(v, p)
    joint_residual.apply(s)
    eq, pos, old = len(s.eq), len(s.pos), len(s.ids)
    joint_scatter.apply(s)
    assert len(s.ids) == old
    joint_scatter.apply(s, flow=True)
    t = joint_scatter.apply(s, flow=True, z=True)
    moments = direct(data, orders)
    _, trace = residual(data, orders)
    parts = physical(data, orders)
    for name, i in s.ids.items():
        if i < first:
            continue
        if name[0] == "scatter":
            v = parts[name[1:-1]][5 if name[-1] == "energy" else 6]
        elif name[0] == "residual":
            v = trace[name[1:]]
        else:
            v = moments[name]
        assert abs(v) <= 10
        values[i] = values[0] * v
    den = lcm(*(q.denominator for q in values.values()))
    exact = {i: int(q * den) for i, q in values.items()}

    def ev(row):
        return sum(exact[i] * v for i, v in row.items())

    cells = {
        (o, dest, key, hit): u
        for (o, dest), groups in t.items()
        for key, row in groups.items()
        for hit, u in row.items()
    }
    assert set(parts) == set(cells)
    for name, u in cells.items():
        for j, r in enumerate([u.r, u.t, u.w, u.mass, u.norm, u.E, u.Z]):
            assert ev(r) == exact[0] * parts[name][j], (
                name,
                j,
                ev(r),
                exact[0] * parts[name][j],
            )
    for i, r in enumerate(s.eq[eq:]):
        assert ev(r) == 0, (i, ev(r))
    for i, r in enumerate(s.pos[pos:]):
        assert ev(r) >= 0, (i, ev(r))
    print(
        sizes,
        len(parts),
        "cells",
        len(s.eq) - eq,
        "equalities",
        len(s.pos) - pos,
        "inequalities",
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    for sample in (h33, asymmetric_h33, refined_h33):
        check(*sample())
