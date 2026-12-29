"""Recompute the degree-stratified variance with actual vector means."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations
from math import lcm
from unittest.mock import patch

import control
import joint_list_variance
import joint_quotient
import review_joint_total_control as fixtures


def check(s, values, contexts, neighbors, high, vec, P, scale, dot, state, positive):
    joint_quotient.apply(s)
    first = len(s.pos)
    blocks = joint_list_variance.split(s)
    direct = defaultdict(Q)
    orders = defaultdict(list)
    for A, B, C in permutations(contexts):
        orders[tuple(map(len, (A, B, C)))].append((A, B, C))

    def deg(i, B, C):
        return len(neighbors[i] & B), len(neighbors[i] & C)

    def center(v):
        return v + scale(-1, P([state], v))

    for key, index in s.ids.items():
        if key[0] != "quotient":
            continue
        _, mode, o, d, h, k = key
        assert mode == "full"
        value = Q()
        for A, B, C in orders[o]:
            X, Y = ((B, A), (C, A), (B, C))[k]
            x = vec([i for i in A if deg(i, B, C) == d])
            y = vec([j for j in B if deg(j, A, C) == h])
            value += 4 * dot(center(P(X, x)), center(P(Y, y)))
        values[index] = value / len(orders[o])

    for scalar, (o, M) in zip(s.pos[first:], blocks.items(), strict=True):
        a = o[0]
        labels = sorted({deg(i, B, C) for A, B, C in orders[o] for i in A})
        assert len(M) == 4 + 2 * len(labels)
        for A, B, C in orders[o]:
            U, V = {}, {}

            def outside(x):
                return x + scale(-1, P(A, x))

            for i in A:
                U[i] = outside(vec(neighbors[i] & B))
                V[i] = outside(vec(neighbors[i] & C))
            u, v = sum(U.values(), vec([])), sum(V.values(), vec([]))
            for i in A:
                x = vec([i])
                y, z = P(B, x), P(C, x)
                k = 4 + 2 * labels.index(deg(i, B, C))
                columns = {
                    0: scale(a, U[i]) + scale(-1, u),
                    1: scale(a, V[i]) + scale(-1, v),
                    2: scale(a, outside(P(C, y))),
                    3: scale(a, outside(P(B, z))),
                    k: scale(a, outside(y)),
                    k + 1: scale(a, outside(z)),
                }
                for j, q in columns.items():
                    for l, r in columns.items():
                        if j <= l:
                            direct[o, j, l] += Q(100, a * len(orders[o])) * dot(q, r)
        G = [[sum((c * values[i] for i, c in row.items()), Q()) for row in line] for line in M]
        for r, line in enumerate(G):
            for t, x in enumerate(line):
                y = direct[o, min(r, t), max(r, t)]
                assert x == y, (o, r, t, x, y)
        weights = [3, 3, 2, 2]
        for h, k in labels:
            weights.extend((3 * (4 - h) + 2 * (4 - k), 2 * (4 - h) + 3 * (4 - k)))
        assert sum(c * values[i] for i, c in scalar.items()) == sum(
            weights[i] * weights[j] * x for i, line in enumerate(G) for j, x in enumerate(line)
        )
        if positive:
            den = lcm(*(x.denominator for line in G for x in line))
            control.psd_rank([[int(x * den) for x in line] for line in G])
    print(
        s.context_sizes,
        sum(len(M) ** 2 for M in blocks.values()),
        "entries",
        len(blocks) if positive else 0,
        "PSD checks",
        flush=True,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    with patch.object(fixtures, "check", check):
        fixtures.formal()
        for case in control.h33, control.asymmetric_h33, control.refined_h33:
            fixtures.real(*case())
