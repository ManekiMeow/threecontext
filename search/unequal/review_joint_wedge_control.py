"""Direct exterior-square controls of same-context defect matrices."""

import functools
import operator
from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations

import control
import control_full
import review_joint as v
import review_joint_wedge
from control_incidence import mul


def check(s, values, contexts, neighbors, events, mass, dot, positive):
    # events[i]=(E f_i,S f_i). Compute the exterior inner product using
    # determinants including imaginary parts up to the final multiplication.
    expected = defaultdict(Q)
    for A, B, C in permutations(contexts):
        o = tuple(map(len, (A, B, C)))
        for i in A:
            for j in A - {i}:
                counts = tuple(
                    tuple(
                        sum(
                            (int(h in neighbors[i]) + 2 * int(h in neighbors[j])) == mask for h in T
                        )
                        for mask in (1, 2, 3)
                    )
                    for T in (A, B, C)
                )
                g = events[i] + events[j]
                H = [[dot(u, w) for w in g] for u in g]

                def wedge(a, b, c, d, H=H):
                    def real(x, y):
                        return x[0] * y[0] - x[1] * y[1]

                    return real(H[a][c], H[b][d]) - real(H[a][d], H[b][c])

                k = 9
                a = wedge(0, 2, 0, 2) + k * wedge(0, 3, 0, 3)
                b = k * (wedge(0, 3, 1, 2) - wedge(0, 2, 1, 3))
                c = k * k * wedge(1, 3, 1, 3) + k * wedge(1, 2, 1, 2)
                if positive:
                    assert min(a, c, a * c - b * b) >= 0
                scal = Q(100, len(s.aut) * len(A) * (len(A) - 1)) / (mass[i] * mass[j])
                for u, z in enumerate([a, b, c]):
                    expected[o, counts, u] += scal * z

    n = 0
    for o, view in s.views.items():
        for p in view.rows(0):
            M = review_joint_wedge.matrix(s, o, p)
            for i, line in enumerate(M):
                for j, entry in enumerate(line):
                    val = sum(c * values[q] for q, c in entry.items())
                    assert val == expected[o, p.counts, i + j], (
                        o,
                        p.counts,
                        i,
                        j,
                        val,
                        expected[o, p.counts, i + j],
                    )
                    n += 1
    pos = len(s.pos)
    review_joint_wedge.apply(s)
    if positive:
        for row in s.pos[pos:]:
            assert sum(c * values[i] for i, c in row.items()) >= 0
    print(s.context_sizes, n, "matrix entries", len(s.pos) - pos, "scalar tests", flush=True)


def formal():
    d = v.Check()
    d.run()
    events = {i: (v.f[i] - v.P([31], v.f[i]), v.S[i]) for i in range(31)}
    check(d.s, d.values, v.contexts, v.N, events, v.p, v.dot, False)


def real(sizes, G):
    data, s, coords = control_full.instance(sizes, G)
    values = {j: Q(q, coords[0]) for j, q in coords.items()}
    G = data.G
    ctx = list(map(set, data.C))
    geo = control.Geometry(G, [[0] * len(G) for _ in G], data.E, data.C, data.one)
    geo.L *= G[-1][-1]
    unit = G[-1][-1] * geo.L**4
    events = {}
    mass = {}
    for A in ctx:
        for i in A:
            x = geo.vector([i])
            state = geo.project(x, [data.state])
            total = functools.reduce(operator.iadd, (geo.project(x, C) for C in ctx), [])
            events[i] = (x + mul(-1, state), mul(2, total) + mul(-3, x + state))
            mass[i] = Q(G[i][i], G[-1][-1])
    check(s, values, ctx, data.E, events, mass, lambda x, y: (Q(geo.inner(x, y), unit), 0), True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    formal()
    for case in control.h33, control.asymmetric_h33, control.refined_h33:
        real(*case())
