"""Verify the projected slots directly at each individual partner."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations

import control
import control_full
import review_joint as v
import review_joint_bessel as slots
from review_joint_centered_control import positive


def check(s, values, G, N, ctx, physical):
    R = [[a for a, _ in row] for row in G]
    I = [[b for _, b in row] for row in G]
    geo = control.Geometry(R, I, N, ctx, 0)
    unit = G[-1][-1][0] * geo.L**4
    truth = defaultdict(int)
    for A, B, C in permutations(map(frozenset, ctx)):
        o = tuple(map(len, (A, B, C)))
        psi = geo.vector(A)
        for k in B:
            entries = defaultdict(lambda: defaultdict(int))
            for i in A:
                u, t = N[i] & B, N[i] & C
                d = len(u), len(t)
                x = geo.vector([i])
                Y = [psi, x, geo.vector(u), geo.vector(t), geo.project(x, B), geo.project(x, C)]
                for j, y in enumerate(Y):
                    for z, a, b in y:
                        h = len(B) * int(k in u) - len(u)
                        entries[d, j][z, 0] += h * a
                        entries[d, j][z, 1] += h * b
                for j, y in enumerate([Y[2], Y[4]], 6):
                    for sign, w in [(len(B), geo.project(y, [k])), (-1, y)]:
                        for z, a, b in w:
                            entries[d, j][z, 0] += sign * a
                            entries[d, j][z, 1] += sign * b
            cols = {
                key: [(z, e[z, 0], e[z, 1]) for z in range(len(G)) if e[z, 0] or e[z, 1]]
                for key, e in entries.items()
            }
            for (d, i), u in cols.items():
                for (e, j), w in cols.items():
                    val = geo.inner(u, w)
                    truth[o, d, i, e, j] += val
                    truth[o, d[0], i, e[0], j] += val

    n = 0
    for o, view in s.views.items():
        for full in (False, True):
            labels, H = slots.matrix(view, full=full)
            block = [[sum(c * values[q] for q, c in e.items()) for e in row] for row in H]
            for i, row in enumerate(block):
                for j, x in enumerate(row):
                    key = o, labels[i // 8], i % 8, labels[j // 8], j % 8
                    expected = Q(10 * truth[key], unit * len(s.aut) * o[1])
                    assert x == expected, (key, x, expected)
                    n += 1
            if physical:
                positive(block)
    print(s.context_sizes, n, "matrix entries", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    d = v.Check()
    d.run()
    check(d.s, d.values, v.G, v.N, v.contexts, False)
    for case in control.h33, control.asymmetric_h33, control.refined_h33:
        data, s, coords = control_full.instance(*case())
        values = {i: Q(q, coords[0]) for i, q in coords.items()}
        G = [[(x, 0) for x in row] for row in data.G]
        check(s, values, G, data.E, data.C, True)
