"""Reconstruct the mixed sixes' contacts, partitions and exact contradictions."""

import gzip
import json
from itertools import combinations, product

import six_into_tens as proof
from audit_across import conditions
from audit_five import expand, unique


def triples(positions, *, short_only=False):
    """Three distinct lists of at least three out of four positions."""
    options = list(combinations(positions, 3))
    if not short_only:
        options.append(tuple(positions))
    return combinations(options, 3)


def signature(left, right):
    """The numbers of hits at each B position recover each triple up to row order."""
    return tuple(
        sorted(
            (sum(b in row for row in left), sum(b in row for row in right))
            for b in range(10)
        )
    )


def patterns():
    """Recover both classifications without using the generator's deletion masks."""
    expected = set()
    for start in range(5):
        U, V = range(4), range(start, start + 4)
        for left, right in product(triples(U, short_only=True), triples(V)):
            if start == 4:
                # The Z events would all see Y by maximality, contrary to SIX_COMMON.
                assert all(set(a).isdisjoint(b) for a, b in product(left, right))
                continue
            expected.add(signature(left, right))

    for left in triples(range(4), short_only=True):
        for z in range(4):
            missed = [j for j, row in enumerate(left) if z not in row]
            assert len(missed) <= 1
            V = missed + list(range(3, 7 - len(missed)))
            for right in triples(V):
                # If z misses y, its neighbors in A seeing y form D_y of size <=2.
                if missed and all(missed[0] in row for row in right):
                    continue
                count = sum(len(row) == 3 for row in right)
                expected.add((count, len(missed)))
    return expected


def matrix(A, T, B, active):
    """Active rows specify exact neighbor sets in the stated target contexts."""
    groups = A | T | B
    edges = {}
    for side in A, T, B:
        for i, j in product(side, repeat=2):
            edges[frozenset((i, j))] = 0
    for source, target, neighbors in active:
        assert set(neighbors) <= target.keys()
        for v in target:
            pair = frozenset((source, v))
            val = int(v in neighbors)
            assert edges.get(pair, val) == val
            edges[pair] = val
    return list(groups.values()), [
        [edges.get(frozenset((i, j))) for j in groups] for i in groups
    ]


Y = ("y0", "y1", "y2")
Z = ("z0", "z1", "z2")
A = {"x": 1, **dict.fromkeys(Z, 1), "restA": 7}


def same(l, h, p, q):
    assert l in (2, 3) and 1 <= h <= 4
    T = {**dict.fromkeys(Y, 1), "z": 1, "restT": 6}
    B = {**dict.fromkeys(range(8 - h), 1), "restB": 2 + h}
    U = list(range(4))
    V = list(range(h)) + list(range(4, 8 - h))

    def lists(positions, count, mask):
        drop = [b for b in positions if b < h and mask & (1 << b)]
        assert 0 <= mask < 2**h and 0 <= count - len(drop) <= 4 - h
        drop.extend(positions[h : h + count - len(drop)])
        return [set(positions) - {b} for b in drop] + [set(positions)] * (3 - count)

    left = lists(U, 3, p)
    right = lists(V, l, q)
    active = [
        ("x", T, Y),
        ("x", B, B.keys() - set(U)),
        ("z", A, Z),
        ("z", B, B.keys() - set(V)),
    ]
    for y, row in zip(Y, left, strict=True):
        active.append((y, B, row))
    for a, row in zip(Z, right, strict=True):
        active.append((a, B, row))
        for y, other in zip(Y, left, strict=True):
            # Maximality recovers every Y,Z contact from the two B-lists.
            active.append((a, {y: 1}, [y] if row.isdisjoint(other) else []))
    return signature(left, right), *matrix(A, T, B, active)


def chain(l, i):
    assert l in (2, 3) and i in (0, 1)
    U = ["b0", "b1", "b2", "b*"]
    B = {**dict.fromkeys(U, 1), "restB": 6}
    left = [set(U) - {b} for b in U[:3]]
    z = U[0] if i else U[-1]
    V = [y for y, row in zip(Y, left, strict=True) if z not in row]
    assert len(V) == i
    other = [f"v{j}" for j in range(4 - i)]
    V.extend(other)
    T = {**dict.fromkeys((*Y, *other), 1), "restT": 3 + i}
    right = [set(V) - {b} for b in V[:l]] + [set(V)] * (3 - l)
    active = [("x", T, Y), ("x", B, ["restB"]), (z, A, Z), (z, T, T.keys() - set(V))]
    for y, row in zip(Y, left, strict=True):
        active.append((y, B, row))
    for a, row in zip(Z, right, strict=True):
        active.append((a, T, row))
        # Seeing a y excludes its complete B-list by triangle freedom.
        for y, forbidden in zip(Y, left, strict=True):
            if y in row:
                active.append((a, dict.fromkeys(forbidden, 1), []))
    return (l, i), *matrix(A, T, B, active)


def contacts(*params):
    return chain(*params) if len(params) == 2 else same(*params)


def main():
    from verify import residual

    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = list(proof.cases())
    orbits = [contacts(*t)[0] for _, t in cases]
    assert len(set(orbits)) == len(orbits) and set(orbits) == patterns()
    with gzip.open(proof.FILE, "rt") as file:
        data = json.load(file, object_pairs_hook=unique)
    values = []
    checked = 0
    for name, t in cases:
        model = proof.system(*t)
        _, sizes, table = contacts(*t)
        checked += conditions(model, sizes, table, order=(11, 10, 10))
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
