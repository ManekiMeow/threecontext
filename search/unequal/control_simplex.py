"""Entry checks for the two-sided simplex construction using labelled events."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations
from math import lcm

import joint_scatter
import joint_simplex
from control import asymmetric_h33, h33, observe, refined_h33
from control_full import instance
from control_joint import verify
from control_scatter import physical


def direct(data, blocks):
    G, E = data.G, data.E
    D = G[-1][-1]
    result = defaultdict(Q)
    forms = defaultdict(Q)
    for perm in permutations(range(3)):
        o = tuple(data.sizes[j] for j in perm)
        A, B, C = [set(data.C[j]) for j in perm]
        factor = Q(
            10,
            D * len(A) * sum(tuple(data.sizes[j] for j in p) == o for p in permutations(range(3))),
        )
        for x in A:
            S = E[x] & B
            T = E[x] & C
            m = len(S)
            d = (m, len(T))
            groups = defaultdict(list)
            for t, side in enumerate((A - {x}, C)):
                for y in side:
                    H = S & E[y]
                    if H:
                        groups[t, len(H)].append((y, H))

            def vector(v, kind):
                # Coefficients of f_y tensor the label indexed by b.
                if isinstance(v, int):
                    if v == 0:
                        row = {(-1, -1): 1}
                    elif v == 1:
                        row = {(x, -1): 1}
                    else:
                        row = {
                            (b, b): 1 if v < 4 else Q(G[b][x], G[b][b])
                            for b in (S if v % 2 == 0 else T)
                        }
                    if kind == "spread":
                        for b in S:
                            row[x, b] = -Q(G[x][b], G[x][x])
                    if kind == "paths":
                        row[x, -1] = -1
                    return row
                t, h, i = v
                return {
                    (y, b): Q(G[y][b], G[y][y]) if i else Q(1, h)
                    for y, H in groups[t, h]
                    for b in H
                }

            for kind in ("base", "simplex", "paths", "spread"):
                name = o, d, kind
                if name not in blocks:
                    continue
                labels = blocks[name][0]
                rows = [vector(v, kind) for v in labels]
                std = kind in ("simplex", "spread")
                for i, u in enumerate(rows):
                    for j, v in enumerate(rows):
                        q = sum(
                            l
                            * r
                            * G[y][z]
                            * ((m * int(b == c) - 1) * lcm(*range(1, m + 1)) if std else 1)
                            for (y, b), l in u.items()
                            for (z, c), r in v.items()
                        )
                        result[name, i, j] += factor * q
                        if (
                            kind == "paths"
                            and i >= 2
                            and j >= 2
                            and labels[i][0] == 0
                            and labels[j][0] == 1
                        ):
                            (_, h, r), (_, k, t) = labels[i], labels[j]
                            forms["simplex", o, d, h, k, r, t] += factor * q
            for (side, h), L in groups.items():
                for y, H in L:
                    for kind, q in [
                        ("norm", sum(G[b][y] for b in H) ** 2),
                        ("energy", sum(G[b][y] ** 2 for b in H)),
                    ]:
                        forms["simplex", o, d, side, h, kind] += factor * Q(q, G[y][y])
    return result, forms


def check(sizes, gram):
    data, s, values = instance(sizes, gram)
    _, orders, _ = observe(sizes, gram)
    old = len(s.ids)
    joint_scatter.apply(s, flow=True)
    base = joint_simplex.apply(s, paths=False)
    blocks = joint_simplex.apply(s)
    assert all(blocks[k] == v for k, v in base.items())
    cells = physical(data, orders)
    entries, forms = direct(data, blocks)
    for name, i in s.ids.items():
        if i < old:
            continue
        if name[0] == "scatter":
            v = cells[name[1:-1]][5]
        else:
            assert name[0] == "simplex"
            v = forms[name]
        assert abs(v) <= 10
        values[i] = values[0] * v
    den = lcm(*(x.denominator for x in values.values()))
    exact = {i: int(v * den) for i, v in values.items()}
    for key, (_, block) in blocks.items():
        for i, line in enumerate(block):
            for j, row in enumerate(line):
                got = sum(exact[k] * c for k, c in row.items())
                wanted = entries[key, i, j] * exact[0]
                assert got == wanted, (key, i, j, got, wanted)
    print(sizes, len(blocks), "simplex family matrices", len(entries), "entries", flush=True)
    verify(s, exact)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    for case in h33, asymmetric_h33, refined_h33:
        check(*case())
