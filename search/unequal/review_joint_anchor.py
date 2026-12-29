"""Direct complex controls for all three physical anchors via labeled sums."""

from collections import defaultdict
from fractions import Fraction as Q

import joint_triples_anchor as anchors
import review_joint as v


def check(d, target, limit=5):
    labels, M = anchors.matrix(d.s, target, limit=limit)
    b = d.s.context_sizes[target]
    truth = defaultdict(Q)
    for order in d.s.aut:
        ctx = [v.contexts[i] for i in order]
        for k in ctx[target]:
            columns = defaultdict(v.Vec)
            for x, X in enumerate(ctx):
                for i in X:
                    lists = [v.N[i] & Y for y, Y in enumerate(ctx) if y != x]
                    active = int(max(map(len, lists)) >= limit)
                    mark = {i} if x == target else v.N[i] & ctx[target]
                    h = b * int(k in mark) - len(mark)
                    for z, u in enumerate([v.psi, v.f[i], *map(v.sumf, lists)]):
                        columns[x, active, z] += u.scale(h)
            for a, x in columns.items():
                for h, y in columns.items():
                    truth[a, h] += v.ip(x, y) * Q(10, b * len(d.s.aut))
    for i, a in enumerate(labels):
        for j, h in enumerate(labels):
            got = d.val(M[i][j])
            assert got == truth[a, h], (target, a, h, got, truth[a, h])
    eq, block = anchors.reduce(target, labels, M)
    assert len(block) == len(M) - 3
    assert all(not d.val(row) for row in eq)
    return len(M) ** 2


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    d = v.Check()
    d.run()
    n = sum(check(d, k) for k in range(3))
    print(d.s.context_sizes, n, "matrix entries")
