"""Independent exact event-level check for the neighbourhood residuals."""

from collections import defaultdict
from fractions import Fraction as Q
from math import lcm

import joint_residual
import joint_swapped
import unequal
from control import (
    assignment,
    asymmetric_h33,
    h33,
    observe,
    psd_rank,
    refined_h33,
    second_projections,
)
from control_swapped import direct


def physical(data, orders):
    G, E = data.G, data.E
    denominator = G[-1][-1]
    result = defaultdict(lambda: [[0] * 5 for _ in range(5)])
    traces = defaultdict(int)
    for o, perms in orders.items():
        factor = Q(10, denominator * len(perms) * o[0])
        for perm in perms:
            A, B, C = [set(data.C[i]) for i in perm]
            for i in A:
                S = E[i] & B
                T = E[i] & C
                d = tuple(min(4, max(3, len(x))) for x in (S, T))
                for j in B:
                    mark = o, d, j in S
                    U = [{j}, {-1}, S, T, {i}]
                    N = (A | C) & E[j]
                    matrix = result[mark]
                    traces[mark] += factor * sum(
                        Q(G[j][y] ** 2, G[y][y]) for y in E[j] & A
                    )
                    for r, L in enumerate(U):
                        for t, R in enumerate(U):
                            base = sum(G[x][z] for x in L for z in R)
                            loss = sum(
                                Q(
                                    sum(G[x][y] for x in L) * sum(G[z][y] for z in R),
                                    G[y][y],
                                )
                                for y in N
                            )
                            matrix[r][t] += factor * (base - loss)
    return result, traces


def check(sizes, gram):
    named, orders, records = observe(sizes, gram)
    s = unequal.build(sizes, records=records, twice=True, star=True)
    data = named.data
    values, _ = assignment(named, orders, s, second_projections(data, orders, s))
    first = len(s.ids)
    joint_swapped.swapped(s)
    eq, pos, psd = len(s.eq), len(s.pos), len(s.blocks)
    before = len(s.ids)
    loose = joint_residual.apply(s, exact=False)
    assert before == len(s.ids)
    strong = joint_residual.apply(s)
    moments = direct(data, orders)
    expected, trace = physical(data, orders)
    for name, i in s.ids.items():
        if i < first:
            continue
        if name[0] == "residual":
            v = trace[name[1:]]
        else:
            v = moments[name]
        assert abs(v) <= 10
        values[i] = values[0] * v
    den = lcm(*(q.denominator for q in values.values()))
    exact = {i: int(q * den) for i, q in values.items()}

    def evaluate(row):
        return sum(exact[i] * v for i, v in row.items())

    assert set(loose) == set(strong) == set(expected)
    for mark, block in strong.items():
        n = len(block)
        for i in range(n):
            for j in range(n):
                observed = evaluate(block[i][j])
                wanted = expected[mark][i][j] * exact[0]
                assert observed == wanted, (mark, i, j, observed, wanted)
    for row in s.eq[eq:]:
        assert evaluate(row) == 0
    for row in s.pos[pos:]:
        assert evaluate(row) >= 0
    for block in s.blocks[psd:]:
        psd_rank([[evaluate(row) for row in line] for line in block])
    print(
        sizes,
        "new exact traces",
        len(s.ids) - before,
        "blocks",
        len(s.blocks) - psd,
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    for sample in (h33, asymmetric_h33, refined_h33):
        check(*sample())
