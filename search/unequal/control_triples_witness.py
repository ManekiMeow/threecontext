"""Form the two witness Grams from actual incidence counts on H33 examples."""

from collections import defaultdict
from math import lcm

import control
import joint_triples_witness as tests
import unequal


def direct(o, orders, contexts, gram):
    scale = lcm(*(gram[j][j] for j in range(len(gram))))
    out = defaultdict(lambda: [[0] * 8 for _ in range(8)])
    for order in orders[o]:
        a, b, c = (contexts[k] for k in order)
        for x in a:
            nb = {i for i in b if gram[x][i]}
            nc = {i for i in c if gram[x][i]}
            d = len(nb), len(nc)
            for i in nb:
                cols = [
                    {j: scale for j in a},
                    {x: scale},
                    {j: scale for j in nb},
                    {j: scale for j in nc},
                    {j: gram[j][x] * (scale // gram[j][j]) for j in b},
                    {i: scale},
                    {},
                    {i: gram[i][x] * (scale // gram[i][i])},
                ]
                prods = [
                    [sum(n * gram[j][k] for j, n in w.items()) for k in range(len(gram))]
                    for w in cols
                ]
                for v in set(c) - nc:
                    if gram[i][v]:
                        continue
                    choices = [y for y in a if gram[v][y]]
                    m = sum(bool(gram[i][y]) for y in choices)
                    assert 1 <= m <= len(choices)
                    cols[6] = {v: scale}
                    prods[6] = [scale * n for n in gram[v]]
                    for tag, weight in (("lower", m - 1), ("upper", len(choices) - m)):
                        block = out[d, tag]
                        for j, z in enumerate(prods):
                            for k, w in enumerate(cols):
                                block[j][k] += 10 * weight * sum(n * z[h] for h, n in w.items())
    return out, scale**2 * sum(gram[j][j] for j in contexts[0]) * len(orders[o])


def check(sizes, gram):
    named, orders, records = control.observe(sizes, gram)
    s = unequal.build(sizes, records=records)
    values, _ = control.assignment(named, orders, s)
    count = 0
    for o in s.views:
        exact, den = direct(o, orders, named.data.C, gram)
        for key, rows in tests.rows(s, o):
            G = exact[key]
            control.psd_rank(G)
            assert min(tests.deficits(o, key, G)) >= 0
            for j, row in enumerate(rows):
                for k, form in enumerate(row):
                    actual = sum(values[i] * t for i, t in form.items())
                    assert den * actual == values[0] * G[j][k], (o, key, j, k)
                    count += 1
    print(sizes, count, "witness entries checked")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for case in control.h33, control.asymmetric_h33, control.refined_h33:
        check(*case())
