"""Exact independent counts on H33, its refinements and local 31-event data."""

from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import lcm
from types import SimpleNamespace

import joint_five_marks as test
from control import asymmetric_h33, h33, psd_rank, refined_h33
from control_edge_totals import physical
from control_full import instance
from unequal import Form


def verify(s, ev):
    assert all(ev(row) == 0 for row in s.eq)
    assert all(ev(row) >= 0 for row in s.pos)
    for block in s.blocks:
        psd_rank([[ev(row) for row in line] for line in block])


def corrections(data, o):
    """Direct event sums for the deleted and appended columns."""
    g, e = data.G, data.E
    scale = lcm(data.L, g[-1][-1])
    out = Counter()
    for order in permutations(range(3)):
        if tuple(data.sizes[j] for j in order) != o:
            continue
        a, b, c = (set(data.C[j]) for j in order)
        for i in a:
            neighbors = e[i] & b
            d = len(neighbors), len(e[i] & c)
            for j in c:
                for side, home in enumerate((a, b)):
                    k = 10 * (len(e[j] & home) - 3)
                    assert k >= 0
                    if j in e[i]:
                        out[d, side, 0] += k * scale * g[j][j]
                        out[d, side, 1] += k * scale * g[i][j]
                        out[d, side, 2] += k * (scale // g[j][j]) * g[i][j] ** 2
                    else:
                        out[d, side, 3] -= k * scale * g[j][j]
                        out[d, side, 5] += k * scale * g[j][j]
                        for z in neighbors:
                            out[d, side, 3] += k * scale * g[j][z]
                            out[d, side, 4] -= k * (scale // g[z][z]) * g[i][z] * g[j][z]
                            out[d, side, 5] -= k * (scale // g[z][z]) * g[j][z] ** 2
    return out


def check(sizes, gram, thresholds):
    data, s, values = instance(sizes, gram)
    den = data.G[-1][-1] * lcm(data.L, data.G[-1][-1]) * len(s.aut)
    roots, left, right = map(set, data.C)
    e = data.E
    x, y, z = thresholds
    counts = {
        "X": sum(x in (len(e[i] & left), len(e[i] & right)) for i in roots),
        "Y": sum(len(e[i] & roots) == y for i in left | right),
        "Z": sum(len(e[i] & (left | right)) == z for i in left | right),
    }
    assert min(counts.values()) >= 1
    contacts = sum(len(e[i] & right) for i in left)

    def ev(form):
        return sum(values[j] * c for j, c in form.items())

    # Recode the point context as an eleven and either line context as a ten.
    # Use synthetic degree thresholds only for assigning class membership.
    def classify(o, d):
        order = tuple(11 if n == sizes[0] else 10 for n in o)
        fake = tuple(
            5 if k == (x if order[0] == 11 else y if size == 11 else z) else 4
            for k, size in zip(d, order[1:], strict=True)
        )
        return test.families(order, fake)

    marks, s.eq, s.blocks, s.pos = 0, [], [], []
    for o, view in s.views.items():
        pair = tuple(i for i, size in enumerate(o) if size != sizes[0])
        ref = Counter()
        for d, _, vals in physical(data, o):
            for j, t in enumerate(vals):
                ref[d, j] += t
        for d in sorted({p.degree() for p in view.rows(0)}):
            test._fixed_edges(s, o, d, pair, contacts)
            for fixed in ({}, counts, {g: k + 1 for g, k in counts.items()}):
                groups = test._weights(s, o, d, "XYZ", fixed, classify)
                for g, row in groups.items():
                    if not fixed:
                        test._positive(s, o, d, row)
                    for j, f in enumerate(row):
                        if f is None:
                            assert j >= 5 and (g == "X") == (o[j - 4] == sizes[0])
                            continue
                        expected = (counts[g] - fixed.get(g, 1)) * ref[d, j]
                        assert den * o[0] * ev(f) == values[0] * expected
                        marks += 1
    assert len(s.ids) == len(values)
    verify(s, ev)
    print(sizes, counts, "marks", marks, "edge equalities", len(s.eq), "blocks", len(s.blocks))
    marks, s.eq, s.blocks, s.pos = 0, [], [], []
    for o, view in s.views.items():
        if o[2] != sizes[0]:
            continue
        extra = corrections(data, o)
        ref = Counter()
        for d, e, vals in physical(data, o):
            for side in (0, 1):
                weight = e[side, 2] - 3 * o[2]
                assert weight >= 0
                for j, t in enumerate(vals):
                    ref[d, side, j] += t * weight
        for d in sorted({p.degree() for p in view.rows(0)}):
            for side in (0, 1):
                row = test._excess(s, o, d, side)
                for j, f in enumerate(row):
                    assert den * o[0] * ev(f) == values[0] * ref[d, side, j]
                    marks += 1
                test._contact_blocks(s, o, d, side, row)
                first, second = s.blocks[-2:]
                changes = [row[4] - first[0][0], row[1] - first[0][1], row[6] - first[1][1]]
                for j, f in enumerate(changes + second[2]):
                    assert den * o[0] * ev(f) == values[0] * extra[d, side, j]
                    marks += 1
    assert len(s.ids) == len(values)
    verify(s, ev)
    print(sizes, "excess marks", marks, "blocks", len(s.blocks))


def local():
    # Rational test points in the three sectors. Exercise the cap and floor
    # rows specific to 31 events without presuming global realizability.
    s = SimpleNamespace(context_sizes=test.SHAPE, eq=[], pos=[], blocks=[])
    for o in ((10, 10, 11), (11, 10, 10)):
        for d in product((3, 4, 5), repeat=2):
            if sum(d) > sum(o[1:]) - 11:
                continue
            t = Q(1, 3)
            m, n = (Q(10 * k, size) for k, size in zip(d, o[1:], strict=True))
            u, v = t * t / m, t * t / n
            assert t >= u + v + t * t / (10 - m - n)
            for a, b in product((False, True), repeat=2):
                vals = (1, t, t * t, m, n, u if a else None, v if b else None)
                den = lcm(*(x.denominator for x in vals if x is not None))
                row = [None if x is None else Form({0: int(den * x)}) for x in vals]
                test._positive(s, o, d, row)
    verify(s, lambda f: f.get(0, 0))
    print("Local conditional inequalities", len(s.pos), "blocks", len(s.blocks))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    local()
    check(*h33(), (4, 3, 2))
    check(*asymmetric_h33(), (5, 4, 3))
    check(*refined_h33(), (8, 4, 4))
