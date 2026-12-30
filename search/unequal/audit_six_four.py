"""Reconstruct the size and overlap choices in SIX_FOUR.md."""

import gzip
import json
from itertools import combinations, permutations, product

import six_four as proof
from audit_across import conditions
from audit_five import expand, unique
from audit_into_eleven import lists


def label(rows, chosen):
    # Sort columns after permuting the four rows along with their flags.
    return min(
        (
            tuple(i in chosen for i in p),
            tuple(sorted(tuple(v in rows[i] for i in p) for v in range(5))),
        )
        for p in permutations(range(4))
    )


def census():
    possible = set()
    for j, h in product(range(4), range(5)):
        if j == 3:
            continue  # contained lists
        if 7 - j + 1 > 10 - h:
            continue
        if j and h < 3:
            continue
        if j == 2 and h < 4:
            continue
        # The h+1 common neighbors in B see 3+ out of 3+j.
        if 1 + h > sum(
            len(list(combinations(range(3 + j), k))) for k in range(3, 4 + j)
        ):
            continue
        possible.add((j, h))
    assert possible == {(0, 0), (1, 3), (2, 4)}
    result = set()
    for seq in proof.OPEN:
        rows = lists(seq)
        for j, h in possible - {(0, 0)}:
            for J in combinations(range(4), j):
                seen = set.union(*(rows[i] for i in J))
                if len(seen) <= h:
                    assert len(seen) == h and all(len(rows[i]) == 3 for i in J)
                    result.add(label(rows, J))
    return result


def contacts(seq, J):
    j = len(J)
    if seq:
        T = {f"y{i}": 1 for i in range(4)} | {"Zonly": 3 - j, "otherT": 3 + j}
        A = {"x": 1, "z": 1, "rest": 8}
        B = dict.fromkeys(range(5), 1) | {"Vonly": 3 - j, "otherB": 3 + j}
        Y = set(T) - {"Zonly", "otherT"}
        Z = {"Zonly"} | {f"y{i}" for i in J}
        U = set(range(5))
        V = {"Vonly"} | set.union(*(lists(seq)[i] for i in J))
    else:
        T = {"Zonly": 3, "four": 4, "otherT": 3}
        A = {"z": 1, "x": 1, "rest": 8}
        B = {"Vonly": 5, "five": 5, "otherB": 1}
        Y, Z, U, V = {"four"}, {"Zonly"}, {"five"}, {"Vonly"}
    groups = T | A | B
    edges = {}

    def put(x, y, v):
        key = frozenset((x, y))
        assert edges.get(key, v) == v
        edges[key] = v

    for side in T, A, B:
        for i, k in product(side, repeat=2):
            put(i, k, 0)
    for x, neighbors, missed in (("x", Y, U), ("z", Z, V)):
        for t in T:
            put(x, t, int(t in neighbors))
        for b in B:
            put(x, b, int(b not in missed))
            if b not in missed:
                for t in neighbors:
                    put(t, b, 0)
    for i, seen in enumerate(lists(seq)):
        for b in B:
            put(f"y{i}", b, int(b in seen))
    if j == 2:
        assert T["Zonly"] == B["Vonly"] == 1
        put("Zonly", "Vonly", 1)
    return list(groups.values()), [
        [edges.get(frozenset((x, y))) for y in groups] for x in groups
    ]


def main():
    from verify import residual

    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = list(proof.cases())
    seen = {label(lists(s), J) for _, (s, J) in cases if s}
    assert seen == census() and len(seen) == len(cases) - 1
    assert sum(t == ((), ()) for _, t in cases) == 1
    with gzip.open(proof.FILE, "rt") as file:
        data = json.load(file, object_pairs_hook=unique)
    values = []
    checked = 0
    for name, t in cases:
        model = proof.system(*t)
        checked += conditions(model, *contacts(*t), limit=8, order=(10, 10, 11))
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
