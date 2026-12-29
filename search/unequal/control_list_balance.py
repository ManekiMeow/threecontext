"""Recompute the quotient-free incidence variance on physical and formal examples."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations
from math import lcm
from unittest.mock import patch

import control
import joint_list_balance
import review_joint_total_control as fixtures


def check(s, values, contexts, neighbors, high, vec, P, scale, dot, state, positive):
    first = len(s.pos)
    blocks = joint_list_balance.apply(s)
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

    def record(o, columns, weight):
        for j, u in enumerate(columns):
            for t, v in enumerate(columns[:j + 1]):
                direct[o, j, t] += weight * dot(u, v)

    for scalar, (o, M) in zip(s.pos[first:], blocks.items(), strict=True):
        a = o[0]
        k = 3
        for A, B, C in orders[o]:
            weight = Q(100, len(orders[o]))

            def exterior(x):
                return x + scale(-1, P(A, x))

            data = []
            goals = [[], []]
            for i in A:
                x = vec([i])
                n, m = vec(neighbors[i] & B), vec(neighbors[i] & C)
                y, z = P(B, x), P(C, x)
                columns = [n, m, P(C, y), P(B, z), y, z]
                for r, h in enumerate(deg(i, B, C)):
                    goals[r].append(scale(h - 4, x))
                    columns.extend((scale(h - 4, y), scale(h - 4, z)))
                data.append(columns)
            totals = [combine(col) for col in zip(*data, strict=True)]
            for columns in data:
                deviations = [scale(a, x) for x in columns]
                for i in range(2):
                    deviations[i] = combine([deviations[i], scale(-1, totals[i])])
                record(o, list(map(exterior, deviations)), k * weight / a)

            # k(M + Z) - A Y + U with the last two columns in U.
            means = list(map(center, totals[:2]))
            projected = [scale(-1, P(A, x)) for x in means]
            projected.extend([vec([])] * 4)
            projected.extend(scale(k, center(x)) for x in totals[6:])
            projected.extend(scale(k, center(combine(col))) for col in goals)
            projected.extend(means)
            record(o, projected, weight)
        G = [[sum((c * values[i] for i, c in row.items()), Q()) for row in line] for line in M]
        for r, line in enumerate(G):
            for t, x in enumerate(line):
                y = direct[o, max(r, t), min(r, t)]
                assert x == y, (o, r, t, x, y)
        weights = [3, 3, 2, 2, 0, 0, -3, -2, -2, -3, 1, 1, 0, 0]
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
