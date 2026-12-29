"""Recompute the class and directed mean Grams on physical and formal examples."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations
from math import lcm
from unittest.mock import patch

import control
import joint_list_means
import joint_quotient
import review_joint_total_control as fixtures


def check(s, values, contexts, neighbors, high, vec, P, scale, dot, state, positive):
    joint_quotient.apply(s)
    blocks = joint_list_means.apply(s)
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

    def record(label, columns, weight, targets=None):
        for i, u in enumerate(columns):
            for j, v in enumerate(columns):
                h = 1 if targets is None else high * int(targets[i] == targets[j]) - 20
                direct[label, i, j] += h * weight * dot(u, v)

    def W(X, Y):
        return combine(scale(len(neighbors[j] & Y) - 3, vec([j])) for j in X)

    for o in blocks:
        if isinstance(o, str):
            continue
        labels = sorted({deg(i, B, C) for A, B, C in orders[o] for i in A})[:-1]
        for A, B, C in orders[o]:
            exterior = [W(X, A) for X in (B, C)]
            columns = [w + scale(-1, P(A, w)) for w in exterior]
            for d in labels:
                u = center(vec([i for i in A if deg(i, B, C) == d]))
                columns.extend([u, P(B, u), P(C, u)])
            record(o, columns, Q(100, len(orders[o])))

    fixed = orders[tuple(s.context_sizes)]
    for physical in fixed:
        columns, targets = [], []
        for X, Y in permutations(physical, 2):
            u = center(W(X, Y))
            for Z in physical:
                columns.append(P(Z, u))
                targets.append(Z)
        record("all", columns, Q(100, len(fixed)))
        record("frame", columns, Q(100, len(fixed)), targets)
    for o, M in blocks.items():
        G = [[sum((c * values[i] for i, c in row.items()), Q()) for row in line] for line in M]
        for r, line in enumerate(G):
            for t, x in enumerate(line):
                y = direct[o, r, t]
                assert x == y, (o, r, t, x, y)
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
