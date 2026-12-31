"""Reconstruct the contacts, scalar bounds and integer contradictions of SIX_TWO_COMPANIONS."""

import gzip
import json
from itertools import product

import six_two_companions as proof
from audit_across import conditions, linear, normalize
from audit_five import expand, unique


def inspect(z, ell, choice):
    # Work with individual event names and collapse to the grouping used in the test.
    S = set(range(4))
    A = set(range(10))
    D = set(range(4, 4 + ell))
    E = A - S - D
    V = set(range(10, 14))
    T = set(range(10, 20))
    Q = T - V
    Z = set(range(20, 23))
    B = set(range(20, 31))
    table = [[None] * 31 for _ in range(31)]

    def put(x, y, v):
        assert table[x][y] in (None, int(v))
        table[x][y] = table[y][x] = int(v)

    def row(x, side, hits):
        assert hits <= side
        for y in side:
            put(x, y, y in hits)

    for side in A, T, B:
        for i in side:
            row(i, side, set())
    row(0, T | B, Q | Z)
    for a in S:
        row(a, V, set())
    for i, b in enumerate(sorted(Z)):
        row(b, T, V - ({10 + i} if i < ell else set()))
        row(b, A, S | ({4 + i} if i < ell else set()))
    for i, a in enumerate(sorted(D)):
        row(a, V, {10 + i})

    def singles(side):
        return [{i} for i in sorted(side)]

    if ell == 2:
        for i, a in enumerate([1, 2, 3]):
            row(a, Q, {14 + i} | ({17, 18, 19} - {17 + i}))
        if choice is None:
            row(12, A, {6, 7, 8})
            row(13, A, E)
            ap = singles(A - E) + [{6, 7, 8}, {9}]
        else:
            for i, letters in enumerate([*choice, "012", "013"]):
                row(10 + i, E, {6 + int(d) for d in letters})
            ap = singles(A)
        groups = ap + singles(T) + singles(Z) + [B - Z]
    else:
        row(13, A, E)
        O = {17, 18, 19}
        K = set(range(23, 23 + choice))
        row(1, Q, O)
        row(1, B, Z | K)
        for t in O:
            for b in K:
                put(t, b, 0)
        groups = (
            [{0}, {1}, {2, 3}]
            + singles(D)
            + [E]
            + singles(V)
            + [Q - O, O]
            + singles(Z)
            + [K, B - Z - K]
        )
    assert sorted(i for g in groups for i in g) == list(range(31))

    def entry(g, h):
        values = {table[x][y] for x, y in product(g, h)}
        assert len(values) == 1
        return values.pop()

    contacts = [[entry(g, h) for h in groups] for g in groups]
    sizes = list(map(len, groups))

    def p(i):
        j = next(j for j, g in enumerate(groups) if i in g)
        return z.gram((j, j), (j, j))

    # Companion groups carry the mass of all members.
    if ell == 2:
        rows = [
            linear([(8, z.one), (-45, p(x)), (-45, p(y))])
            for x, y in [(0, 1), (0, 2), (0, 3), (20, 22), (21, 22)]
        ]
        rows.append(linear([(7, z.one)] + [(-20, p(i)) for i in S]))
    else:
        rows = [
            linear([(8, z.one), (-45, p(0)), (-45, p(1))]),
            linear([(16, z.one), (-90, p(0)), (-45, p(2))]),
        ]
    extra = set(normalize(rows))
    old = z.pos
    assert extra <= set(normalize(old))
    try:
        z.pos = [r for r in old if next(normalize([r])) not in extra]
        return conditions(z, sizes, contacts, order=(10, 10, 11), limit=8)
    finally:
        z.pos = old


def main():
    from verify import residual

    if not __debug__:
        raise RuntimeError("Enable assertions")
    with gzip.open(proof.FILE, "rt") as fp:
        data = json.load(fp, object_pairs_hook=unique)
    assert len(data) == 8
    for args in proof.cases():
        key = proof.key(*args)
        z = proof.build(*args)
        pairs = inspect(z, *args)
        c = data.pop(key)
        row = expand(z, c)
        k, v = residual(z, c)
        assert row == [k] + [v.get(i, 0) for i in range(1, len(z.ids))]
        upper = k + 10 * sum(map(abs, row[1:]))
        assert upper < 0
        print(key, pairs, upper, flush=True)
    assert not data


if __name__ == "__main__":
    main()
