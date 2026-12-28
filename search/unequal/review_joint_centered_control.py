"""Independent exact controls of centered pair Grams on physical and formal examples."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations

import control
import control_full
import control_quotient
import joint_covariance
import joint_quotient
import review_joint as v
import review_joint_centered as centered
import review_joint_strong
from control_incidence import mul


def positive(G):
    """Unpivoted rational Schur complements, permitting zero columns."""
    while G:
        d = G[0][0]
        if d:
            assert d > 0
            G = [[x - row[0] * y / d for x, y in zip(row[1:], G[0][1:])] for row in G[1:]]
        else:
            assert not any(G[0])
            G = [row[1:] for row in G[1:]]


def check(s, values, contexts, neighbors, events, proj, dot, psd):
    target = defaultdict(Q)

    def add(key, scale, cols):
        for i, u in enumerate(cols):
            for j, w in enumerate(cols):
                target[key, i, j] += scale * dot(u, w)

    for a, b, c in permutations(map(frozenset, contexts)):
        o = tuple(map(len, (a, b, c)))
        for i in a:
            for j in a - {i}:
                counts = tuple(
                    tuple(
                        sum(
                            (int(h in neighbors[i]) + 2 * int(h in neighbors[j])) == mask
                            for h in side
                        )
                        for mask in (1, 2, 3)
                    )
                    for side in (a, b, c)
                )
                u = Q(100, len(s.aut) * len(a) * (len(a) - 1))
                cols = [x for k in (i, j) for x in (events[k][0], proj[k, b], proj[k, c])]
                add(("same", o, counts), u, cols)
                add(("compact", o, counts), u, [events[i][1], events[j][1]])
                add(("cap", o, counts), u * (len(a) - 9), [events[i][0], events[j][0]])
                add(("cap", o, counts), -u, [events[i][1], events[j][1]])
            for j in b:
                d = (len(neighbors[i] & b), len(neighbors[i] & c))
                h = (len(neighbors[j] & a), len(neighbors[j] & c))
                edge = j in neighbors[i]
                u = Q(100, len(s.aut) * (len(a) * len(b) if edge else 1))
                cols = [x for k in (i, j) for x in (proj[k, c], events[k][1])]
                add(("edge" if edge else "missing", o, (d, h)), u, cols)
    n = 0
    for compact in (False, True):
        for key, M in centered.rows(s, cap=not compact, compact=compact):
            H = [[sum(values[i] * x for i, x in e.items()) for e in row] for row in M]
            tag, o, counts = key
            if compact and tag == "same":
                key = ("compact", o, counts)
            for i, row in enumerate(H):
                for j, y in enumerate(row):
                    a, b = (2 * i + 1, 2 * j + 1) if compact and tag != "same" else (i, j)
                    want = target[key, a, b]
                    assert y == want, (key, i, j, y, want)
                    n += 1
            if psd:
                positive(H)
    start = len(s.blocks)
    centered.apply(s, cap=True)
    print(
        s.context_sizes,
        n,
        "matrix entries",
        len(s.blocks) - start,
        "blocks including caps",
        flush=True,
    )


def formal():
    d = v.Check()
    d.run()
    joint_covariance.apply(d.s)
    joint_quotient.apply(d.s)
    review_joint_strong.Strong.additional(d)
    events = {i: (v.f[i] - v.P([31], v.f[i]), v.S[i]) for i in range(31)}
    proj = {
        (i, frozenset(C)): v.P(C, v.f[i]) - v.P([31], v.f[i]) for C in v.contexts for i in range(31)
    }
    check(d.s, d.values, v.contexts, v.N, events, proj, v.ip, False)


def real(sizes, G):
    data, s, coords = control_full.instance(sizes, G)
    values = {j: Q(q, coords[0]) for j, q in coords.items()}
    joint_quotient.apply(s)
    sums, _ = control_quotient.truth(data, control.observe(sizes, G)[1], "full")
    for key, index in s.ids.items():
        if key[0] == "quotient":
            values[index] = sums[key]
    G = data.G
    ctx = list(map(set, data.C))
    geo = control.Geometry(G, [[0] * len(G) for _ in G], data.E, data.C, data.one)
    geo.L *= G[-1][-1]
    unit = G[-1][-1] * geo.L**4
    events, proj = {}, {}
    for a in ctx:
        for i in a:
            x = geo.vector([i])
            state = geo.project(x, [data.state])
            total = []
            for C in ctx:
                y = geo.project(x, C)
                total += y
                proj[i, frozenset(C)] = y + mul(-1, state)
            events[i] = (x + mul(-1, state), mul(2, total) + mul(-3, x + state))
    check(s, values, ctx, data.E, events, proj, lambda x, y: Q(geo.inner(x, y), unit), True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    formal()
    for case in control.h33, control.asymmetric_h33, control.refined_h33:
        real(*case())
