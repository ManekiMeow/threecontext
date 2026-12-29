"""Count moments after the four jointly verified degree-three-or-four bounds."""

from itertools import combinations_with_replacement
from joint_population import rows
from unequal import total
from joint_cert import A


def apply(s):
    if s.context_sizes != A or any(
        k not in (3, 4) for v in s.views.values() for p in v.rows(0) for k in p.degree()
    ):
        raise ValueError("Requires degrees three and four at 31")
    gram, centre = rows(s)
    labels = sorted({i for i, j in centre})
    one = {None: 1}

    def count(side, pred):
        return {(k, 0): 1 for k in labels if k[0] == side and pred(k[1])}

    def inner(x, y):
        return total((a * b) * gram[i, j] for i, a in x.items() for j, b in y.items())

    u = count(0, lambda d: d[0] == 4)
    h = count(2, lambda d: d == (4, 4))
    t = {(k, 0): d.count(4) for k in labels for i, d in [k] if i == 2}
    groups = [(u, 2, 5), (h, 0, 1), (t, 0, 5)]
    tests = [one]
    for k in labels:
        tests.extend([{(k, 0): 1}, {(k, 1): 1}, {(k, 0): 10, (k, 1): -9}])
    slacks = []
    for group, lo, hi in groups:
        for i in range(lo, hi):
            s.pos.append(
                inner(group, group) - (2 * i + 1) * inner(one, group) + i * (i + 1) * s.one
            )
        below = {**group, None: -lo}
        above = {j: -v for j, v in group.items()}
        above[None] = hi
        slacks.extend([below, above])
        for form in tests:
            s.pos.extend([inner(form, below), inner(form, above)])
    for x, y in combinations_with_replacement(slacks, 2):
        s.pos.append(inner(x, y))
    s.eq.append(inner(h, h) - inner(h, one))
    # No ordered pair of distinct double fours in the eleven.
    for p in s.views[11, 10, 10].rows(0):
        if p.degree() == p.degree(1) == (4, 4):
            s.eq.append(p.r)
    for o, v in s.views.items():
        a, b, c = o
        if a == b == 10:
            s.pos.append(90 * total(p.r for p in v.rows(0) if p.counts[1][2] >= 2) - 2 * s.one)
    s.dedup()
