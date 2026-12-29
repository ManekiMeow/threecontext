"""Recompute the compact frame variance on physical and formal examples."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations
from math import lcm
from unittest.mock import patch

import control
import joint_list_frames
import joint_quotient
import review_joint_total_control as fixtures


def check(s, values, contexts, neighbors, high, vec, P, scale, dot, state, positive):
    joint_quotient.apply(s)
    first = len(s.pos)
    blocks = joint_list_frames.apply(s)
    direct = defaultdict(Q)
    orders = defaultdict(list)
    for A, B, C in permutations(contexts):
        orders[tuple(map(len, (A, B, C)))].append((A, B, C))

    def deg(i, B, C):
        return len(neighbors[i] & B), len(neighbors[i] & C)

    def center(v):
        return v + scale(-1, P([state], v))

    def combine(col):
        z = sum(col, vec([]))
        if not positive:
            return z
        # The real geometry convention concatenates terms. Combine like
        # indices before forming all products involving the total.
        terms = defaultdict(lambda: (0, 0))
        for i, r, t in z:
            u, v = terms[i]
            terms[i] = u + r, v + t
        return [(i, u, v) for i, (u, v) in terms.items() if u or v]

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
        for A, B, C in orders[o]:
            data = []
            for i in A:
                x = vec([i])
                n, m = vec(neighbors[i] & B), vec(neighbors[i] & C)
                y, z = P(B, x), P(C, x)
                data.append([n, m, y, z, P(C, n), P(B, m), P(C, y), P(B, z)])
            totals = [combine(col) for col in zip(*data, strict=True)]
            outer = [x + scale(-1, P(A, x)) for x in totals]
            outer = [scale(20, x) for x in outer] + [scale(5, x) for x in outer[:2]]
            for j, u in enumerate(outer):
                for k, v in enumerate(outer[: j + 1]):
                    direct[o, j, k] += Q(100, len(orders[o])) * dot(u, v)

            slots = [B, C, B, C, C, B, C, B]
            weight = Q(100, a * len(orders[o]) * (high - 20))
            for row in data:
                triples = []
                for x, y, z in zip(row, totals, slots, strict=True):
                    r = center(scale(a, x) + scale(-1, y))
                    direct_sum = [
                        scale(20, P(A, r)),
                        scale(high - 20, r) if z == B else vec([]),
                        scale(high - 20, r) if z == C else vec([]),
                    ]
                    triples.append((direct_sum, combine(direct_sum)))
                for j, (xx, u) in enumerate(triples):
                    for k, (yy, v) in enumerate(triples[: j + 1]):
                        orth = sum(dot(x, y) for x, y in zip(xx, yy, strict=True))
                        direct[o, j, k] += weight * (high * orth - 20 * dot(u, v))

        G = [[sum((c * values[i] for i, c in row.items()), Q()) for row in line] for line in M]
        for r, line in enumerate(G):
            for t, x in enumerate(line):
                y = direct[o, max(r, t), min(r, t)]
                assert x == y, (o, r, t, x, y)
        weights = [1, -1, 1, -1, -2, 2, -2, 2, 1, -1]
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
