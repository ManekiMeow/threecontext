"""Form anchored tensor columns from each physical label on H33 and its splits."""

from collections import defaultdict

import control
import joint_triples_anchor as anchor
import unequal


def direct(data, orders, target, labels, limit):
    block = [[0] * len(labels) for _ in labels]
    gram = data.G
    for order in orders:
        ctx = [set(data.C[k]) for k in order]
        for v in ctx[target]:
            cols = defaultdict(lambda: defaultdict(int))
            for x, X in enumerate(ctx):
                Y, Z = [q for j, q in enumerate(ctx) if j != x]
                for i in X:
                    L, M = Y & data.E[i], Z & data.E[i]
                    d = len(L), len(M)
                    h = d if limit is None else int(max(d) >= limit)
                    mark = {i} if x == target else data.E[i] & ctx[target]
                    k = len(ctx[target]) * (v in mark) - len(mark)
                    for j, part in enumerate((X, {i}, L, M)):
                        for t in part:
                            cols[x, h, j][t] += k
            assert set(cols) <= set(labels)
            for i, left in enumerate(labels):
                dot = [sum(g * row[u] for u, g in cols[left].items()) for row in gram]
                for j, right in enumerate(labels):
                    block[i][j] += 10 * sum(g * dot[u] for u, g in cols[right].items())
    return block, len(orders) * data.sizes[target] * sum(gram[j][j] for j in data.C[0])


def check(sizes, G):
    named, orders, records = control.observe(sizes, G)
    s = unequal.build(sizes, records=records)
    values, _ = control.assignment(named, orders, s)

    def val(f):
        return sum(values[j] * k for j, k in f.items())

    count = 0
    for target in range(3):
        for limit in (5, None):
            labels, block = anchor.matrix(s, target, limit)
            exact, scale = direct(named.data, orders[sizes], target, labels, limit)
            control.psd_rank(exact)
            eq, small = anchor.reduce(target, labels, block)
            assert all(val(g) == 0 for g in eq)
            assert len(small) == len(block) - 3
            for i, row in enumerate(block):
                for j, f in enumerate(row):
                    assert scale * val(f) == values[0] * exact[i][j], (sizes, target, limit, i, j)
                    count += 1
    print(sizes, count, "anchored entries checked")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for case in control.h33, control.asymmetric_h33, control.refined_h33:
        check(*case())
