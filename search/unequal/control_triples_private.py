"""Compare the private-list Gram with direct labels on maximal H33 examples."""

from collections import defaultdict
from math import lcm

import control
import joint_triples_private
import unequal


def direct(o, orders, contexts, gram):
    scale = lcm(*(gram[j][j] for j in range(len(gram))))
    squares = defaultdict(lambda: [[0] * 9 for _ in range(9)])
    for order in orders[o]:
        a, b, c = (contexts[k] for k in order)
        for x in a:
            nb = {i for i in b if gram[x][i]}
            nc = {i for i in c if gram[x][i]}
            d = len(nb), len(nc)
            for v in set(c) - nc:
                common = {i for i in nb if gram[v][i]}
                t = len(common)
                assert t
                for y in a:
                    if not gram[v][y]:
                        continue
                    assert x != y
                    r = sum(not gram[y][i] for i in nb)
                    u = sum(bool(gram[y][i]) for i in set(c) - nc)
                    if min(r, u) == 1:
                        assert common == {i for i in nb if not gram[y][i]}
                        continue
                    cols = [
                        {i: scale for i in a},
                        {x: scale},
                        {i: scale for i in nb},
                        {i: scale for i in nc},
                        {i: gram[i][x] * (scale // gram[i][i]) for i in b},
                        {y: scale},
                        {v: scale},
                        {i: scale for i in common},
                        {i: gram[i][x] * (scale // gram[i][i]) for i in common},
                    ]
                    for j, w in enumerate(cols):
                        prods = [
                            sum(n * gram[i][k] for i, n in w.items()) for k in range(len(gram))
                        ]
                        for k, z in enumerate(cols):
                            squares[d, t][j][k] += 10 * sum(n * prods[i] for i, n in z.items())
    return squares, scale**2 * sum(gram[j][j] for j in contexts[0]) * len(orders[o])


def check(sizes, gram):
    named, orders, records = control.observe(sizes, gram)
    s = unequal.build(sizes, records=records)
    values, _ = control.assignment(named, orders, s)
    count = 0
    for o in s.views:
        exact, den = direct(o, orders, named.data.C, gram)
        for key, rows in joint_triples_private.rows(s, o):
            G = exact[key]
            control.psd_rank(G)
            assert min(joint_triples_private.deficits(o, key, G)) >= 0
            for j, row in enumerate(rows):
                for k, form in enumerate(row):
                    actual = sum(values[i] * t for i, t in form.items())
                    assert den * actual == values[0] * G[j][k], (o, key, j, k)
                    count += 1
    print(sizes, count, "private-list entries checked")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for case in control.h33, control.asymmetric_h33, control.refined_h33:
        check(*case())
