"""Reconstruct the contacts and certificates for opposite sixes across the tens."""

import gzip
import json
from itertools import product

import six_opposed as proof
from audit_across import conditions
from audit_five import expand, unique


def partitions():
    """Recover the two shared rows' degrees and the possible outside splits."""
    for ap, aq, bp, bq in product((3, 4), repeat=4):
        # The lists on each side are distinct. Order the rows by A-degree.
        if ap > aq or min(ap, aq) == 4 or min(bp, bq) == 4:
            continue
        # A positions seeing just p match B positions seeing just q and conversely.
        if (4 - aq, 4 - ap) != (4 - bp, 4 - bq):
            continue
        if aq == 4:
            assert (ap, bp, bq) == (3, 4, 3)
            yield True, 0, 0
            continue
        assert (ap, aq, bp, bq) == (3, 3, 3, 3)
        # r and u have two inner contacts each. Each common position other
        # than the root needs three neighbors among the opposite remainders.
        for i, j in product(range(7), repeat=2):
            if i <= j and 2 + i >= 3 and 6 - j >= 3:
                yield False, i, j


def contacts(full, i, j):
    T = {"p": 1, "q": 1, "r": 1, "u": 1, "rest": 7}
    A = {"x": 1, "a": 1, "ap": 1, "aq": 1}
    B = {"b": 1, "c": 1, "bp": 1, "bq": 1}
    V, U = set(A), set(B)
    A.update({"D": i, "E": 6 - i} if i else {"outsideA": 6})
    B.update({"F": j, "G": 6 - j} if j else {"outsideB": 6})
    groups = T | A | B
    edges = {}

    def put(x, y, value):
        key = frozenset((x, y))
        assert edges.get(key, value) == value
        edges[key] = value

    for side in T, A, B:
        for x, y in product(side, repeat=2):
            put(x, y, 0)
    # The p,q lists specify subsets of each four-set. In the full case
    # q sees all of V and p all of U.
    P = {"x", "a", "ap", "b", "c", "bp"}
    Q = {"x", "a", "aq", "b", "c", "bq"}
    if full:
        P |= U
        Q |= V
    for v in A | B:
        put("p", v, int(v in P))
        put("q", v, int(v in Q))
    for v, w in product(V, U):
        # A shared neighbor forbids a contact. If none, each sees just
        # one of p,q, so the pair is forced by maximality at the missing entry.
        put(v, w, int(not any({v, w} <= H for H in (P, Q))))

    for root, other, last, side, inner, opposite, D, E in (
        ("x", "b", "r", A, V, U, "D", "E"),
        ("b", "x", "u", B, U, V, "F", "G"),
    ):
        put(root, "rest", 0)
        for w in opposite:
            put(last, w, int(w != other))
        # The list of last on the opposite side misses only the root
        # of that side within its four-set. Use maximality on each v.
        for v in inner:
            put(
                last,
                v,
                int(not any(edges[frozenset((v, w))] for w in opposite - {other})),
            )
        for v in side.keys() - inner:
            put(other, v, 1)
            put("u" if other == "b" else "r", v, 0)
        if full:
            continue
        put(last, D, 1)
        put(last, E, 0)
        for w in opposite - {other}:
            put(D, w, 0)
            available = side[E] + sum(edges[frozenset((v, w))] for v in inner)
            assert available >= 3
            if available == 3:
                put(E, w, 1)

    return list(groups.values()), [
        [edges.get(frozenset((x, y))) for y in groups] for x in groups
    ]


def main():
    from verify import residual

    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = list(proof.cases())
    assert sorted(case[1:] for case in cases) == sorted(partitions())
    with gzip.open(proof.FILE, "rt") as file:
        data = json.load(file, object_pairs_hook=unique)
    values = []
    checked = 0
    for name, f, i, j in cases:
        model = proof.system(f, i, j)
        checked += conditions(model, *contacts(f, i, j))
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
