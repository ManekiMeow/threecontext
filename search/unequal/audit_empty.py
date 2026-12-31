"""Reconstruct the contacts at an uncovered member of E, then replay each certificate."""

import gzip
import json
from collections import Counter
from itertools import permutations

import six_empty as proof
from audit_across import conditions
from audit_five import expand, unique

Y = set(range(3))
R = set(range(3, 10))
T = Y | R
x, c = 10, 11
D = {i: {12 + 2 * i, 13 + 2 * i} for i in Y}
E = {18, 19, 20}
A = {x, c} | set.union(*D.values()) | E
U = set(range(21, 25))
W = set(range(25, 31))
B = U | W
star = 24
f = 18
groups = [[i] for i in sorted(Y)]
ag = [[x], [c]] + list(D.values())
bg = [[i] for i in sorted(U)]


def check(z, groups, J, L=None, marked=None):
    g = [[None] * 31 for _ in range(31)]

    def row(i, context, target):
        assert set(target) <= set(context)
        for t in context:
            assert g[i][t] in (None, int(t in target)), (i, t, target, g[i][t])
            g[i][t] = g[t][i] = int(t in target)

    for context in T, A, B:
        for i in context:
            row(i, context, set())
    row(x, T, Y)
    row(x, B, W)
    row(c, U, set())
    for i in Y:
        row(i, B, U - {i + 21})
        row(i, A, D[i] | {x, c})
        for d in D[i]:
            row(d, U, {i + 21})
    row(star, A, E)
    row(star, T, Y | J)
    for r in J:
        row(r, E | {c}, set())
    if L:
        row(f, T, R - set.union(*L))
        row(f, B, {star, 25, 26})
        for i, s in enumerate(L):
            row(i + 25, T, s)
    if marked is not None:
        K, H, forced = marked
        assert not K & J
        row(c, T, Y | K)
        row(c, B, W - H)
        for i in K:
            row(i, W - H, set())
            if len(K) == 1:
                row(i, H, H)
        for b, (allowed, required) in forced.items():
            row(b, required | (E - allowed), required)
    assert sorted(i for r in groups for i in r) == list(range(31))

    def grouped(a, b):
        values = {g[i][j] for i in a for j in b}
        assert len(values) == 1
        return values.pop()

    mat = [[grouped(a, b) for b in groups] for a in groups]
    return conditions(z, list(map(len, groups)), mat, order=(10, 11, 10))


def empty():
    P = set(range(6, 10))
    lists = [P - {i} for i in sorted(P)] + [P]
    types = Counter()
    for a, b in permutations(lists, 2):
        for J in [set()] + [{j} for j in P]:
            meet = [len(a & J), len(b & J)]
            m = max(len(a), len(b))
            kind = None if not J else (0 if min(meet) == 0 else 2 if m == 3 else 1)
            types[m, kind] += 1
    print(types)
    assert (
        set(types) == set(proof.cases())
        and len(types) == len(list(proof.cases())) == 6
        and sum(types.values()) == 100
    )
    for m, j in types:
        L = [P - {6}, P - ({7} if m == 3 else set())]
        J = set() if j is None else {6 + j}
        cells = {}
        for i in sorted(P):
            cells.setdefault((i in J, i in L[0], i in L[1]), set()).add(i)
        new = (
            groups
            + [R - P]
            + list(cells.values())
            + ag
            + [[f], E - {f}]
            + bg
            + [[25], [26], W - {25, 26}]
        )
        z = proof.build(m, j)
        yield proof.key(m, j), z, check(z, new, J, L=L)


def audit(file, cases):
    from verify import residual

    with gzip.open(file, "rt") as fp:
        data = json.load(fp, object_pairs_hook=unique)
    total = 0
    ups = []
    for name, z, count in cases:
        cert = data.pop(name)
        row = expand(z, cert)
        k, v = residual(z, cert)
        assert row == [k] + [v.get(i, 0) for i in range(1, len(z.ids))]
        upper = k + 10 * sum(map(abs, row[1:]))
        assert upper < 0
        total += count
        print(name, count, upper, flush=True)
        ups.append(upper)
    assert not data
    print(
        len(ups), "certificates,", total, "column pairs, largest upper bound", max(ups)
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    audit(proof.FILE, empty())
