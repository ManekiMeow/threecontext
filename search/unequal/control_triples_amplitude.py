"""Exact controls using differences between individual third-list vectors."""

from itertools import combinations
from math import lcm

import control
import joint_triples_amplitude
import unequal


def check(sizes, gram):
    named, orders, records = control.observe(sizes, gram)
    s = unequal.build(sizes, records=records)
    values, _ = control.assignment(named, orders, s)
    contexts = named.data.C
    one = sum(gram[i][i] for i in contexts[0])
    den = lcm(*(gram[i][i] for i in range(len(gram))))
    dims = []
    for o, group in orders.items():
        labels, tags, lo, block = joint_triples_amplitude.matrix(s, o)
        n = len(labels)
        dims.append(len(block))
        direct = [[0 for _ in block] for _ in block]
        for ai, bi, ci in group:
            a, b, c = (contexts[k] for k in (ai, bi, ci))

            def deg(i, side):
                return sum(bool(gram[i][j]) for j in side)

            for i in b:
                D = gram[i][i]
                center = deg(i, a), deg(i, c)
                assert center[1] >= lo
                samples = [[0] * len(block) for _ in range(center[1] - lo)]
                for v in c:
                    if gram[v][i]:
                        continue
                    row = [0] * len(block)
                    if center in tags:
                        row[2 * n + tags.index(center)] = D
                    for y in a:
                        if gram[y][i] and gram[y][v]:
                            j = labels.index((deg(y, b), deg(y, c)))
                            row[j] += D
                            row[n + j] += gram[i][y]
                    samples.append(row)
                assert len(samples) == len(c) - lo
                for x, y in combinations(samples, 2):
                    diff = [(k, r - u) for k, (r, u) in enumerate(zip(x, y)) if r != u]
                    for j, r in diff:
                        for k, u in diff:
                            direct[j][k] += 10 * (den // D) * r * u
        control.psd_rank(direct)
        for i, row in enumerate(block):
            for j, val in enumerate(row):
                actual = sum(values[k] * t for k, t in val.items())
                assert direct[i][j] * values[0] == actual * den * one * len(group), (o, i, j)
    print(sizes, "orders of the checked matrices", sorted(dims))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for case in control.h33, control.asymmetric_h33, control.refined_h33:
        check(*case())
