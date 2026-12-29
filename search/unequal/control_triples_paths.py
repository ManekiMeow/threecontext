"""Form every path vector directly on labeled H33 examples."""

from collections import defaultdict
from math import lcm

import control
import joint_triples_paths
import unequal


def direct(o, orders, groups, contexts, gram):
    scale = lcm(*(gram[j][j] for j in range(len(gram))))
    n = 10 + 2 * len(groups)
    G = [[0] * n for _ in range(n)]
    for order in orders[o]:
        a, b, c = (contexts[k] for k in order)
        for i in a:
            cols = [defaultdict(int) for _ in range(n)]
            cols[1][i] = scale
            for j in a:
                cols[0][j] = scale
            for r, (side, other) in enumerate(((b, c), (c, b))):
                for y in side:
                    cols[2 + r][y] = gram[y][i] * (scale // gram[y][y])
                    if not gram[y][i]:
                        continue
                    d = (sum(bool(gram[y][z]) for z in target) for target in (a, other))
                    tag = tuple(int(k > 3) for k in d)
                    j = 10 + 2 * groups.index((r, tag))
                    for z in a:
                        cols[j][z] += scale
                        if gram[y][z]:
                            cols[6 + 2 * r][z] += scale
                    cols[j + 1][y] += scale
                    for z in other:
                        if gram[y][z]:
                            cols[4 + r][z] += gram[z][y] * (scale // gram[z][z])
                            cols[7 + 2 * r][z] += scale
            for j, v in enumerate(cols):
                products = [sum(t * gram[x][y] for x, t in v.items()) for y in range(len(gram))]
                for k, w in enumerate(cols):
                    G[j][k] += 10 * sum(products[y] * t for y, t in w.items())
    return G, scale**2 * sum(gram[j][j] for j in contexts[0]) * len(orders[o])


def check(sizes, gram):
    named, orders, records = control.observe(sizes, gram)
    s = unequal.build(sizes, records=records, twice=True)
    matrices = control.second_projections(named.data, orders, s)
    values, _ = control.assignment(named, orders, s, matrices)
    count = 0
    for o in s.views:
        groups, rows = joint_triples_paths.matrix(s, o)
        exact, den = direct(o, orders, groups, named.data.C, gram)
        control.psd_rank(exact)
        for j, row in enumerate(rows):
            for k, form in enumerate(row):
                actual = sum(values[i] * t for i, t in form.items())
                assert den * actual == values[0] * exact[j][k], (o, j, k)
                count += 1
    print(sizes, count, "path Gram entries checked")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for case in control.h33, control.asymmetric_h33, control.refined_h33:
        check(*case())
