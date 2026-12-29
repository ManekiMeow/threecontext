"""Direct vector differences on H33, two splits and a formal complex example."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import lcm
from unittest.mock import patch

import control
import joint_list_variance
import review_joint_total_control as fixtures


def check(s, values, contexts, neighbors, high, vec, P, scale, dot, state, positive):
    start = len(s.pos)
    blocks = joint_list_variance.apply(s)
    assert len(s.pos) == start + len(blocks)
    direct = defaultdict(Q)
    for A, B, C in permutations(contexts):
        o = tuple(map(len, (A, B, C)))
        if o not in blocks:
            continue

        def columns(i):
            x = vec([i])
            u, v = P(B, x), P(C, x)
            raw = [vec(neighbors[i] & B), vec(neighbors[i] & C), u, v, P(C, u), P(B, v)]
            return [z + scale(-1, P(A, z)) for z in raw]

        table = {i: columns(i) for i in A}

        # Precompute products to avoid expanding large vector differences.
        def product(i, j, r, t):
            return dot(table[i][r], table[j][t])

        for r in range(6):
            for t in range(r, 6):
                diagonal = {i: product(i, i, r, t) for i in A}
                entry = sum(
                    diagonal[i] + diagonal[j] - product(i, j, r, t) - product(j, i, r, t)
                    for i, j in combinations(A, 2)
                )
                direct[o, r, t] += Q(100, len(s.aut)) * entry
    for scalar, (o, block) in zip(s.pos[start:], blocks.items(), strict=True):
        G = [[sum((c * values[i] for i, c in row.items()), Q()) for row in line] for line in block]
        for r, line in enumerate(G):
            for t, x in enumerate(line):
                y = direct[o, min(r, t), max(r, t)]
                assert x == y, (o, r, t, x, y)
        weights = (3, 3, 2, 2, 2, 2)
        assert sum(c * values[i] for i, c in scalar.items()) == sum(
            weights[i] * weights[j] * x for i, row in enumerate(G) for j, x in enumerate(row)
        )
        if positive:
            den = lcm(*(x.denominator for line in G for x in line))
            control.psd_rank([[int(x * den) for x in line] for line in G])
    print(
        s.context_sizes,
        36 * len(blocks),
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
