"""Reconstruct local types, contacts and integer bounds for SIX_INTO_ELEVEN."""

import gzip
import json
from itertools import combinations, permutations, product

import six_into_eleven as proof
from audit_across import conditions
from audit_five import expand, unique


def label(lists):
    """Sort columns of the contact matrix after ordering the marked rows."""
    return min(
        tuple(sorted(tuple(b in row for row in rows) for b in range(5)))
        for rows in permutations(lists)
    )


def patterns(k):
    U = set(range(5))
    choices = [set(c) for size in (3, 4, 5) for c in combinations(U, size)]
    for rows in combinations(choices, k):
        if set.union(*rows) != U:
            continue
        if sum((a < b and len(b - a) == 1) for a, b in permutations(rows, 2)) <= 1:
            yield label(rows)


def lists(masks):
    return [{i for i in range(5) if not m & (1 << i)} for m in masks]


def pairs():
    """Size restrictions for a pair of (6,4) rows in one ten."""
    possible = set()
    for j, h in product(range(4), range(5)):
        # j common neighbors out of four, h common omissions out of five.
        if 10 - h < 8 - j + 1 or 10 - (8 - j) < 3:
            continue
        if sum(len(list(combinations(range(h), d))) for d in range(3, h + 1)) < j:
            continue
        possible.add((j, h))
    assert possible == {(3, 4)}
    for rows in combinations(
        [set(row) for size in (3, 4) for row in combinations(range(4), size)], 3
    ):
        if sum(a < b for a, b in permutations(rows, 2)) <= 1:
            assert sorted(map(len, rows)) == [3, 3, 3]


def contacts(seq):
    if seq:
        Y = lists(seq)
        T = {f"y{i}": 1 for i in range(4)} | {"unmarked": 6}
        A = {"x": 1, "others": 9}
        B = {f"b{i}": 1 for i in range(5)} | {"W": 6}
    else:
        T = {"y0": 1, "y1": 1, "y2": 1, "p": 1, "q": 1, "unmarked": 5}
        A = {"x": 1, "z": 1, "others": 8}
        B = {f"b{i}": 1 for i in range(4)} | {"u": 1, "v": 1, "W": 5}
    groups = T | A | B
    edges = {}

    def put(x, y, v):
        key = frozenset((x, y))
        assert edges.get(key, v) == v
        edges[key] = v

    for side in T, A, B:
        for i, j in product(side, repeat=2):
            put(i, j, 0)
    if seq:
        for i, row in enumerate(Y):
            for b in B:
                put(f"y{i}", b, int(b in {f"b{u}" for u in row}))
        for t in T:
            put("x", t, int(t != "unmarked"))
        for b in B:
            put("x", b, int(b == "W"))
    else:
        for i in range(3):
            for b in B:
                put(f"y{i}", b, int(b.startswith("b") and b != f"b{i}"))
        for a, p, u, v in (("x", "p", "u", "v"), ("z", "q", "v", "u")):
            for t in T:
                put(a, t, int(t.startswith("y") or t == p))
            for b in B:
                put(a, b, int(b in ("W", v)))
            for b in ("u", "v", "W"):
                put(p, b, int(b == u))
    return list(groups.values()), [
        [edges.get(frozenset((a, b))) for b in groups] for a in groups
    ]


def main():
    from verify import residual

    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = list(proof.cases())
    assert [seq for _, seq in cases if not seq] == [()]
    for k in (3, 4):
        types = list(proof.patterns(k))
        labels = {label(lists(t)) for t in types}
        assert len(types) == len(labels) and labels == set(patterns(k))
    removed = {s for _, s in cases if s}
    assert (
        len(removed) == 18 and set(types) - removed == proof.OPEN and len(types) == 24
    )
    for s in proof.OPEN:
        rows = lists(s)
        assert max(map(len, rows)) <= 4 and sum(len(r) == 4 for r in rows) <= 2
        assert not any(a <= b for a, b in permutations(rows, 2))
        assert not set.intersection(*rows)
    pairs()
    with gzip.open(proof.FILE, "rt") as file:
        data = json.load(file, object_pairs_hook=unique)
    values = []
    checked = 0
    for name, seq in cases:
        model = proof.system(seq)
        checked += conditions(model, *contacts(seq), limit=9, order=(10, 10, 11))
        cert = data.pop(name)
        r = expand(model, cert)
        c, v = residual(model, cert)
        assert r == [c] + [v.get(i, 0) for i in range(1, len(r))]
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
