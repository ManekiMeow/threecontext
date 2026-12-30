"""Audit the six patterns for two sixes with a shared eleven-neighbor."""

import gzip
import json
from itertools import combinations, permutations, product

import six_shared as proof
from audit_across import conditions
from audit_five import expand, unique


def canonical(left, right):
    """Permute the three common columns and allow exchanging the two roots."""
    return min(
        tuple(sorted(tuple(sorted(p[h] for h in row)) for row in (left, right)))
        for p in ((0, *order) for order in permutations((1, 2, 3)))
    )


def patterns():
    """Private lists must hit their own fourth position and at least two common ones."""
    options = [
        frozenset(subset) for size in (2, 3) for subset in combinations((1, 2, 3), size)
    ]
    pairs = []
    for a, b in combinations(options, 2):
        pairs.append(tuple(sum({1, 2, 3} - row) for row in (a, b)))
    return {canonical(l, r) for l, r in product(pairs, repeat=2)}


def contacts(left, right):
    T = {"shared": 1, "l1": 1, "l2": 1, "r1": 1, "r2": 1, "rest": 6}
    A = {"x": 1, "z": 1, "other": 8}
    B = {1: 1, 2: 1, 3: 1, "L": 1, "R": 1, "W": 5}
    groups = T | A | B
    edges = {}

    def put(x, y, value):
        key = frozenset((x, y))
        assert edges.get(key, value) == value
        edges[key] = value

    for side in T, A, B:
        for i, j in product(side, repeat=2):
            put(i, j, 0)
    common = {1, 2, 3}
    for b in B:
        put("shared", b, int(b in common))
    for root, fourth, rows, omissions in [
        ("x", "L", ("l1", "l2"), left),
        ("z", "R", ("r1", "r2"), right),
    ]:
        missed = common | {fourth}
        assert len(set(omissions)) == len(omissions) == 2
        for y in T:
            put(root, y, int(y in rows or y == "shared"))
        for b in B:
            put(root, b, int(b not in missed))
        for y, h in zip(rows, omissions, strict=True):
            assert h in common | {0}
            neighbors = missed - {h}
            assert len(neighbors) >= 3 and neighbors != common
            for b in B:
                put(y, b, int(b in neighbors))
    return list(groups.values()), [
        [edges.get(frozenset((x, y))) for y in groups] for x in groups
    ]


def main():
    from verify import residual

    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = list(proof.cases())
    orbits = [canonical(left, right) for _, left, right in cases]
    assert len(orbits) == len(set(orbits)) and set(orbits) == patterns()
    with gzip.open(proof.FILE, "rt") as file:
        data = json.load(file, object_pairs_hook=unique)
    values = []
    checked = 0
    for name, left, right in cases:
        model = proof.system(left, right)
        checked += conditions(model, *contacts(left, right), limit=8)
        cert = data.pop(name)
        r = expand(model, cert)
        c, v = residual(model, cert)
        assert r == [c] + [v.get(h, 0) for h in range(1, len(r))]
        values.append(c + 10 * sum(map(abs, r[1:])))
    assert not data and max(values) < 0
    print(
        len(values),
        "certificates,",
        checked,
        "column pairs, largest upper bound",
        max(values),
    )


if __name__ == "__main__":
    main()
