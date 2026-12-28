"""Exact labeled common-event controls. No minimality or 31-event floor on the splits."""

from collections import defaultdict
from fractions import Fraction as Q

import joint_path_energy as tests
import unequal
from control import asymmetric_h33, assignment, h33, observe, refined_h33
from control_swapped import direct


def check(sizes, gram):
    named, orders, records = observe(sizes, gram)
    data = named.data
    s = unequal.build(sizes, records)
    values, _ = assignment(named, orders, s)
    table = direct(data, orders)
    for key, value in table.items():
        if key[0] in ("path_cov", "wedge_second", "path_edge"):
            values[next(iter(s.var(*key)))] = values[0] * value

    def evaluate(row):
        return Q(sum(v * values[j] for j, v in row.items()), values[0])

    nfields = neq = nblocks = 0
    G, E = data.G, data.E
    den = G[-1][-1]
    for o, permutations in orders.items():
        mixes = defaultdict(Q)
        for order in permutations:
            A, B, C = [set(data.C[k]) for k in order]
            for i in A:
                d = len(E[i] & B), len(E[i] & C)
                for j in E[i] & B:
                    mixes[d] += Q(100 * G[i][j] * G[j][j], len(permutations) * o[0] * den**2)
        for d, x in mixes.items():
            values[next(iter(s.var("rect_mix", o, d)))] = values[0] * x

    nscatter = nslopes = 0
    for o, permutations in orders.items():
        a, b, c = o
        if b > c:
            continue
        scatter = defaultdict(Q)
        direct_paths = defaultdict(lambda: [Q(0) for _ in range(7)])
        for order in permutations:
            A, B, C = [set(data.C[k]) for k in order]
            for y in B:
                for z in C:
                    mids = A & E[y] & E[z]
                    ends = [
                        (min(4, len(E[u] & V)), min(4, len(E[u] & A))) for u, V in ((y, C), (z, B))
                    ]
                    ends0 = list(ends)
                    if b == c:
                        ends.sort()
                    for i in mids:
                        T = Q(10 * G[i][i], den)
                        q = Q(10 * (G[i][y] + G[i][z]), den)
                        for pos, (j, side) in enumerate(((z, C), (y, B))):
                            q0 = Q(10 * G[i][j], den)
                            noise = (q0 - T / len(E[i] & side)) ** 2 / T
                            scatter[0 if b == c else pos, ends0[pos], 0] += noise * (10 - 9 * T)
                        field = direct_paths[(*ends, len(mids))]
                        for idx, z0 in enumerate((1, T, q, q * q / T, q * q, T * q, T * T)):
                            field[idx] += z0
        count = b * c * len(permutations)
        for label, fields in tests.rows(s, o):
            expected = direct_paths.pop(label)
            assert [count * evaluate(row) for row in fields] == expected
            nfields += len(fields)
            _, t, x, w, f, g, h = expected
            for k, block in enumerate(tests.blocks(fields, floor=True)):
                u, v = (10, -9) if not k else (-2431, 9000)
                A, B, C = (count * evaluate(row) for row in (block[0][0], block[0][1], block[1][1]))
                assert (A, B, C) == (u * t + v * h, u * x + v * g, u * w + v * f)
                if not k:
                    assert A >= 0 and C >= 0 and A * C >= B * B
                    nblocks += 1
        assert not direct_paths
        for label, scale, row in tests.scatter(s, o):
            assert evaluate(row) * len(permutations) == scale * scatter.pop(label), (
                sizes,
                o,
                label,
            )
            assert evaluate(row) >= 0
            nscatter += 1
        assert not scatter
        for (side, label, cut), block in tests.slopes(s, o):
            entries = [[Q(0) for _ in range(3)] for _ in range(3)]
            for order in permutations:
                A, B, C = [set(data.C[k]) for k in order]
                for centers, other in (
                    [(B, C), (C, B)] if b == c else [(B, C), (C, B)][side : side + 1]
                ):
                    for y in centers:
                        if label != (min(4, len(E[y] & other)), min(4, len(E[y] & A))):
                            continue
                        for i in A & E[y]:
                            marks = (1, Q(10 * G[i][i], den), Q(10 * G[i][y], den))
                            for u, x in enumerate(marks):
                                for v, z in enumerate(marks):
                                    entries[u][v] += abs(len(E[i] & other) - cut) * x * z
            assert entries == [[evaluate(x) * len(permutations) for x in line] for line in block]
            nslopes += 1
        for key, left, right in tests.balances(s, o):
            assert evaluate(left) == evaluate(right), (o, key)
            neq += 1
    tests.apply(s)
    print(
        sizes,
        nfields,
        "entries",
        neq,
        "balances",
        nblocks,
        "cap matrices",
        nscatter,
        "scatter rows",
        nslopes,
        "degree-weighted edge Grams",
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for example in h33, asymmetric_h33, refined_h33:
        check(*example())
