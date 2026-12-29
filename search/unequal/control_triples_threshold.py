"""Direct integer control of the private-list threshold and coverage Grams."""

from collections import defaultdict
from math import lcm

import control
import joint_triples_threshold as tests
import unequal


def direct(o, orders, contexts, gram):
    scale = lcm(*(gram[j][j] for j in range(len(gram))))
    out = defaultdict(lambda: [[0] * 7 for _ in range(7)])
    for order in orders[o]:
        a, b, c = (contexts[k] for k in order)
        for x in a:
            nb = {i for i in b if gram[x][i]}
            nc = {i for i in c if gram[x][i]}
            d = len(nb), len(nc)
            cols = [
                {i: scale for i in a},
                {x: scale},
                {i: scale for i in nb},
                {i: scale for i in nc},
                {i: gram[i][x] * (scale // gram[i][i]) for i in b},
            ]
            prods = [
                [sum(n * gram[i][k] for i, n in w.items()) for k in range(len(gram))] for w in cols
            ]
            for y in a:
                if x == y:
                    continue
                R = {i for i in nb if not gram[y][i]}
                U = {v for v in set(c) - nc if gram[y][v]}
                if not U:
                    assert not R
                    continue
                t = {v: sum(bool(gram[v][i]) for i in R) for v in U}
                assert min(t.values()) >= 1
                assert all(any(gram[v][i] for v in U) for i in R)
                mixed = prods + [[n * scale for n in gram[y]]]
                square = [
                    [sum(n * z[i] for i, n in w.items()) for w in cols + [{y: scale}]]
                    for z in mixed
                ]

                def add(key, weight, square=square):
                    block = out[key]
                    for i in range(6):
                        for j in range(6):
                            block[i][j] += 10 * weight * square[i][j]
                    return block

                add((d, "edges", 0), sum(t.values()) - max(len(R), len(U)))
                for v in U:
                    for k in range(max(t[v], 2), len(R)):
                        block = add((d, "cut", k), 1)
                        for j in range(6):
                            block[j][6] += 10 * scale * mixed[j][v]
                            block[6][j] = block[j][6]
                        block[6][6] += 10 * scale**2 * gram[v][v]
    return out, scale**2 * sum(gram[j][j] for j in contexts[0]) * len(orders[o])


def check(sizes, gram):
    named, orders, records = control.observe(sizes, gram)
    s = unequal.build(sizes, records=records)
    values, _ = control.assignment(named, orders, s)
    count = 0
    for o in s.views:
        exact, den = direct(o, orders, named.data.C, gram)
        for key, rows in tests.rows(s, o):
            n = len(rows)
            G = [r[:n] for r in exact[key][:n]]
            control.psd_rank(G)
            assert min(tests.deficits(o, key, G)) >= 0
            for j, row in enumerate(rows):
                for k, form in enumerate(row):
                    actual = sum(values[i] * t for i, t in form.items())
                    assert den * actual == values[0] * G[j][k], (o, key, j, k)
                    count += 1
    print(sizes, count, "threshold entries checked")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for case in control.h33, control.asymmetric_h33, control.refined_h33:
        check(*case())
