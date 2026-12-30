"""Audit two roots whose disjoint triples lie in the eleven."""

import gzip
import json
from itertools import combinations, product

import six_disjoint as proof
from audit_across import conditions
from audit_five import expand, unique


def signature(left, right):
    """Mark each B position by how many members of each triple see it.

    A count of two forces one distinct deletion, three forces no deletion,
    and zero is outside the four-set. This reconstructs the triples up to
    independent permutations of their rows. Also allow swapping the roots.
    """
    pairs = tuple(zip(left, right, strict=True))
    return min(tuple(sorted(pairs)), tuple(sorted((b, a) for a, b in pairs)))


def patterns():
    """Choose three distinct lists on each of two four-sets, with no masks."""
    columns = range(10)

    def degrees(start):
        positions = range(start, start + 4)
        possible = list(combinations(positions, 3)) + [tuple(positions)]
        for triple in combinations(possible, 3):
            yield tuple(sum(b in row for row in triple) for b in columns)

    # Six rows in the eleven need at least six columns by shifted Hall.
    result = set()
    for union in (6, 7, 8):
        for left, right in product(degrees(0), degrees(union - 4)):
            result.add(signature(left, right))
    return result


def contacts(t):
    l, r, h, p, q = t
    assert h in (0, 1, 2)
    T = {"L1": 1, "L2": 1, "L3": 1, "R1": 1, "R2": 1, "R3": 1, "rest": 5}
    A = {"x": 1, "z": 1, "other": 8}
    common = [f"b{i}" for i in range(h)]
    left = [f"a{i}" for i in range(4 - h)]
    right = [f"c{i}" for i in range(4 - h)]
    B = {v: 1 for v in common + left + right}
    B["outside"] = 10 - len(B)
    groups = T | A | B
    edges = {}

    def put(x, y, value):
        key = frozenset((x, y))
        assert edges.get(key, value) == value
        edges[key] = value

    for side in T, A, B:
        for i, j in product(side, repeat=2):
            put(i, j, 0)
    counts = []
    for root, private, label, number, mask in (
        ("x", left, "L", l, p),
        ("z", right, "R", r, q),
    ):
        assert 0 <= mask < 2**h and number in (2, 3)
        missed = set(common + private)
        rows = [y for y in T if y.startswith(label)]
        for y in T:
            put(root, y, int(y in rows))
        for b in B:
            put(root, b, int(b not in missed))
        deleted = [b for i, b in enumerate(common) if mask & (1 << i)]
        assert 0 <= number - len(deleted) <= len(private)
        deleted += private[: number - len(deleted)]
        for y in rows:
            seen = set(missed)
            if deleted:
                seen.remove(deleted.pop(0))
            for b in B:
                put(y, b, int(b in seen))
        assert not deleted
        counts.append(
            [
                sum(edges[frozenset((b, y))] for y in rows)
                for b in B
                for _ in range(B[b])
            ]
        )
    matrix = [[edges.get(frozenset((x, y))) for y in groups] for x in groups]
    return signature(*counts), list(groups.values()), matrix


def main():
    from verify import residual

    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = list(proof.cases())
    orbits = [contacts(t)[0] for _, t in cases]
    assert len(set(orbits)) == len(orbits) and set(orbits) == patterns()
    with gzip.open(proof.FILE, "rt") as file:
        data = json.load(file, object_pairs_hook=unique)
    values = []
    checked = 0
    for name, t in cases:
        model = proof.system(t)
        _, sizes, matrix = contacts(t)
        checked += conditions(model, sizes, matrix, limit=8)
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
