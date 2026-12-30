"""Audit opposite sixes across an edge, including the two simultaneous marks."""

import gzip
import json
from itertools import combinations, product

import six_adjacent as proof
from audit_across import conditions
from audit_five import expand, unique

LAST = (3, 3, 1, 1)


def partitions():
    """Recover the number of short lists and the possible marks in either order."""
    four = range(4)
    possible = list(combinations(four, 3)) + [tuple(four)]
    labels = set()
    for rows in combinations(possible, 3):
        degrees = [sum(b in row for row in rows) for b in four]
        assert min(degrees) >= 2
        labels.add(degrees.count(2))
    assert labels == {2, 3}
    result = {
        (l, r, None, None)
        for l, r in product(labels, repeat=2)
        if l <= r and (l, r) != (3, 3)
    }

    # At (3,3) label the unique common column in each four-set by 3.
    # The pair of marks must agree on their mutual contact. Any nonexceptional
    # mark on either side suffices for a single-mark test after exchanging A,B.
    masks = [set(row) for size in range(5) for row in combinations(four, size)]
    for left, right in product(masks, repeat=2):
        if (3 in left) != (3 in right):
            continue
        tests = {(3, 3, len(x - {3}), int(3 in x)) for x in (left, right)}
        if tests == {LAST}:
            assert len(left) == len(right) == 2 and 3 in left and 3 in right
            # The remaining singleton choices are permuted independently.
            result.add(LAST)
        else:
            result.update(tests - {LAST})
    return result


def contacts(l, r, j, t):
    Y, Z = ["y1", "y2", "y3"], ["z1", "z2", "z3"]
    U, V = ["u1", "u2", "u3", "u*"], ["v1", "v2", "v3", "v*"]
    T = dict.fromkeys(Y + Z, 1) | {"outside": 5}
    A = dict.fromkeys(["x", *V], 1) | {"otherA": 5}
    B = dict.fromkeys(["b", *U], 1) | {"otherB": 5}
    groups = T | A | B
    edges = {}

    def put(x, y, value):
        key = frozenset((x, y))
        assert edges.get(key, value) == value
        edges[key] = value

    for side in T, A, B:
        for x, y in product(side, repeat=2):
            put(x, y, 0)
    lists = {}
    for root, rows, side, missed, short in (("x", Y, B, U, l), ("b", Z, A, V, r)):
        for y in T:
            put(root, y, int(y in rows))
        for w in side:
            put(root, w, int(w not in missed))
        for i, y in enumerate(rows):
            seen = set(missed)
            if i < short:
                seen.remove(missed[i])
            lists[y] = seen
            for w in side:
                put(y, w, int(w in seen))

    def mark(special, opposite, rows, other):
        assert l == r == 3
        assert all(special in lists[z] for z in other)
        hit = set(opposite[:j])
        if t:
            hit.add(opposite[-1])
        for w in opposite:
            put(special, w, int(w in hit))
        for w, z in product(hit, other):
            put(w, z, 0)
        # Each row's entire list lies in opposite, so nonadjacency
        # to special is equivalent by maximality to a common contact there.
        for y in rows:
            put(special, y, int(lists[y].isdisjoint(hit)))
        if all(edges[frozenset((special, y))] for y in Y + Z):
            put(special, "outside", 0)  # all directed degrees are at most six

    if j is not None:
        mark("v*", U, Y, Z)
        if (l, r, j, t) == LAST:
            mark("u*", V, Z, Y)
    matrix = [[edges.get(frozenset((x, y))) for y in groups] for x in groups]
    return list(groups.values()), matrix


def main():
    from verify import residual

    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = list(proof.cases())
    seen = {case[1:] for case in cases}
    assert len(cases) == len(seen) and seen == partitions()
    with gzip.open(proof.FILE, "rt") as file:
        data = json.load(file, object_pairs_hook=unique)
    values = []
    checked = 0
    for name, l, r, j, t in cases:
        model = proof.system(l, r, j, t)
        checked += conditions(model, *contacts(l, r, j, t), extra=j is not None)
        cert = data.pop(name)
        alt = expand(model, cert)
        c, v = residual(model, cert)
        assert alt == [c] + [v.get(h, 0) for h in range(1, len(alt))]
        values.append(c + 10 * sum(map(abs, alt[1:])))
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
