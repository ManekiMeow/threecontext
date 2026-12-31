"""Reconstruct the contacts from individual events and check the matching alternatives."""

from itertools import permutations, product

import six_matching as proof
from audit_empty import E, R, W, ag, audit, bg, check, groups


def coverage():
    positions = range(3)
    subsets = [{i} for i in positions] + [set(positions) - {i} for i in positions]
    count = fail = 0
    for lists in product(subsets, repeat=3):
        if set.union(*lists) != set(positions):
            continue
        count += 1
        matchings = [
            p
            for p in permutations(positions)
            if all(p[i] in lists[i] for i in positions)
        ]
        if not matchings:
            fail += 1
            assert any(
                sorted(map(sorted, lists))
                == sorted([[i], [i], sorted(set(positions) - {i})])
                for i in positions
            )
    print(count, "labelled patterns with", fail, "exceptions to matching")
    assert fail == 9


def cases():
    expected = set()
    for d_t, d_b in [(4, 4), (4, 3), (5, 3)]:
        k, h = d_t - 3, 6 - d_b
        expected.update({("116", k, h, j) for j in (0, 1)})
        expected.add(("hall", k, h, 0))
    assert set(proof.cases()) == expected and len(list(proof.cases())) == len(expected)
    for mode, k, h, j in sorted(expected):
        J = {3 + k} if j else set()
        K = set(range(3, 3 + k))
        H = set(range(25, 25 + h))
        new = (
            groups
            + [K]
            + ([J] if J else [])
            + [R - K - J]
            + ag
            + [[e] for e in sorted(E)]
            + bg
            + [H, W - H]
        )
        if mode == "116":
            forced = {21: ({18}, {18}), 22: ({18}, {18}), 23: ({19, 20}, {19, 20})}
        else:
            assert mode == "hall"
            forced = {i + 21: (E, {i + 18}) for i in range(3)}
        z = proof.build(mode, k, h, j)
        yield proof.key(mode, k, h, j), z, check(z, new, J, marked=(K, H, forced))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    coverage()
    audit(proof.FILE, cases())
