"""Check every entry of the contact covariance with explicit physical labels."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations
from unittest.mock import patch

import control
import review_joint_centered_control as fixtures
import review_joint_contact as contact


def check(s, values, contexts, neighbors, events, proj, dot, psd):
    target = defaultdict(Q)
    for a, b, c in permutations(map(frozenset, contexts)):
        o = tuple(map(len, (a, b, c)))
        # Determine the list in B literally, using the singleton at each event of B.
        label = {}
        cols = {}
        for side, source, opposite in ((0, a, b), (1, b, a)):
            for i in source:
                cls = (side, (len(neighbors[i] & opposite), len(neighbors[i] & c)))
                support = neighbors[i] & b if side == 0 else {i}
                label[i] = [len(b) * int(t in support) - len(support) for t in sorted(b)]
                cols[i] = (cls, (proj[i, c], events[i][1]))
        for i, (left, x) in cols.items():
            for j, (right, y) in cols.items():
                weight = Q(
                    100 * sum(v * w for v, w in zip(label[i], label[j], strict=True)),
                    len(s.aut) * len(b),
                )
                for u, v in enumerate(x):
                    for z, w in enumerate(y):
                        target[o, left, u, right, z] += weight * dot(v, w)
    count = 0
    for o in s.views:
        classes, M = contact.matrix(s, o)
        G = [[sum(values[i] * x for i, x in e.items()) for e in row] for row in M]
        for i, row in enumerate(G):
            for j, x in enumerate(row):
                key = o, classes[i // 2], i % 2, classes[j // 2], j % 2
                assert x == target[key], (key, x, target[key])
                count += 1
        if psd:
            fixtures.positive(G)
    contact.apply(s)
    print(s.context_sizes, count, "matrix entries", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    with patch.object(fixtures, "check", check):
        fixtures.formal()
        for case in control.h33, control.asymmetric_h33, control.refined_h33:
            fixtures.real(*case())
