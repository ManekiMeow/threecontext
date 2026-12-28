"""Check the direction labels and all population tests against exact event sums."""

from fractions import Fraction as Q
from itertools import product, combinations
from types import SimpleNamespace
from unittest.mock import patch
from joint_five import A, CASES, families, joint_population, presence
from unequal import Form


def check(case, swap, fixed, edges):
    # Synthetic populations including even a (5,5) in C to test the classifier
    # before screening. No realizability claim.
    a = [(5, 5), (4, 3)] + [(3, 3)] * 8
    b = [(4, 5), (4, 4), (4, 3)] + [(3, 3)] * 7
    c = [(5, 5), (5, 3), (3, 5)] + [(4, 3)] * 8
    if "X" not in case:
        c = [(min(i, 4), min(j, 4)) for i, j in c]
    if "Z" not in case:
        a = [(4, 5), (4, 3), (4, 3)] + [(3, 3)] * 7
    if "Y" not in case:
        a, b = [[(i, min(j, 4)) for i, j in t] for t in (a, b)]
    if swap:
        a, b, c = b, a, [d[::-1] for d in c]
    data = {}
    labels = set()
    for side, events in enumerate((a, b, c)):
        for j, d in enumerate(events):
            label = side, d
            labels.add(label)
            for k, v in enumerate([1, Q(10, len(events)) + Q(2 * j - len(events) + 1, 200)]):
                data[label, k] = data.get((label, k), 0) + v
    labels = sorted(labels)
    marks = [None] + [(i, k) for i in labels for k in (0, 1)]
    data[None] = 1
    gram = {(u, v): Form({0: data[u] * data[v]}) for u in marks for v in marks}
    centre = {(i, j): None for i in labels for j in labels}
    system = SimpleNamespace(eq=[], pos=[], one=Form({0: 1}), dedup=lambda: None)
    with patch.object(joint_population, "rows", return_value=(gram, centre)):
        presence(system, case, fixed, edges)
    counts = dict(X=3, Y=2, Z=1)
    eq, pos = [], []
    for g in case:
        n = counts[g]
        m = n - fixed.get(g, 1)
        out = eq if g in fixed else pos
        out.append(m)
        for i in labels:
            u, v = data[i, 0], data[i, 1]
            out.extend((m * u, m * v, m * (10 * u - 9 * v)))
        for k in range(1, (11 if g == "X" else 20)):
            pos.append((n - k) * (n - k - 1))
    for g, h in combinations(case, 2):
        pos.append((counts[g] - 1) * (counts[h] - 1))
    if edges is not None:
        eq.extend((33 - edges) * data[i] for i in marks)
    assert [row.get(0, 0) for row in system.eq] == eq
    assert [row.get(0, 0) for row in system.pos] == pos


def run():
    for d in product((3, 4, 5), repeat=2):
        ten = ("Y" if d[1] == 5 else "") + ("Z" if d[0] == 5 else "")
        assert families(A, d) == ten == families((10, 11, 10), d[::-1])
        assert families((11, 10, 10), d) == ("X" if max(d) == 5 else "")
    for case in CASES:
        for swap in (False, True):
            check(case, swap, {}, None)
            check(case, swap, {case[0]: 2}, 33)
            check(case, swap, dict.fromkeys(case, 4), 35)
    print("Seven direction sets, both orders of the tens, 42 population tests passed")


if __name__ == "__main__":
    run()
