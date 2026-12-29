"""Recount marked-list incidences on H33 and a formal (10,10,11) example."""

from fractions import Fraction
from itertools import combinations

import control
import joint_triples_packing as pack
import review_joint
import unequal


def direct(order, N, D, h, k, q):
    """Lower counts charge to actual pairs, upper counts allow every eligible pair."""
    A, B, C = order
    X = {x: N[x] & C for x in A | B}
    assert len({frozenset(X[x]) for x in A}) == len(A)
    assert min(len(X[i]) for i in B) >= k
    s = len(C) - k - h

    def w(events):
        return sum(D[t] for t in events)

    def add(out, vals):
        for j, z in enumerate(vals):
            out[j] += z

    base, linear, charged, pair = ([0] * 5 for _ in range(4))
    claims = set()
    for x in A:
        if len(X[x]) != h:
            continue
        for i in B & N[x]:
            if len(X[i]) != k:
                continue
            assert X[x].isdisjoint(X[i])
            T = C - X[x] - X[i]
            add(base, [D[i], w(C - T), w(X[i]), w(C - T), w(X[x])])
            Y = [
                y
                for y in (N[i] & A) - {x}
                if len(N[y] & B) <= q and X[y] - X[x] == T and len(X[y] & X[x]) <= 1
            ]
            for y in Y:
                add(linear, [D[i], w(C - T), w(X[i]), w(C - X[y]), w(X[x] - X[y])])
            for y, z in combinations(Y, 2):
                key = frozenset((y, z)), i
                assert X[y] & X[z] == T and key not in claims
                claims.add(key)
                add(charged, [D[i], w(C - T), w(X[i]), w(C - X[y] - X[z]), w(X[x] - X[y] - X[z])])
    for y, z in combinations(A, 2):
        T = X[y] & X[z]
        if (
            len(T) != s
            or max(len(X[y] - T), len(X[z] - T)) > 1
            or max(len(N[y] & B), len(N[z] & B)) > q
        ):
            continue
        for i in N[y] & N[z] & B:
            claims.discard((frozenset((y, z)), i))
            add(pair, [D[i], w(C - T)] + [w(C - X[y] - X[z])] * 3)
    assert not claims
    for a, b, c, d in zip(base, linear, charged, pair, strict=True):
        assert c <= d and min(a - b + c, 3 * a - 2 * b + c) >= 0
    return base, linear, pair


def check(s, orders, N, D, val):
    count = active = 0
    for o, v in s.views.items():
        k = min(len(N[i] & C) for A, B, C in orders[o] for i in B)
        limits = sorted({p.degree()[0] for p in v.rows(0)})
        for h in sorted({p.degree()[1] for p in v.rows(0)}):
            if k + h >= o[2]:
                continue
            base, linear, pairs = pack.parts(v, h, k, limits)
            for q in limits:
                exact = [direct(order, N, D, h, k, q) for order in orders[o]]
                for j, forms in enumerate([base, linear[q], pairs[q]]):
                    for i, f in enumerate(forms):
                        expected = sum(x[j][i] for x in exact)
                        assert len(exact) * val(f) == expected, (o, h, k, q, j, i, val(f), expected)
                        count += 1
                        active += expected != 0
            for key, row in pack.rows(v, h, k, limits):
                assert val(row) >= 0, key
    print(s.context_sizes, count, "packing entries checked,", active, "nonzero")


def h33():
    sizes, G = control.h33()
    named, orders, records = control.observe(sizes, G)
    s = unequal.build(sizes, records=records)
    values, _ = control.assignment(named, orders, s)

    def val(f):
        return Fraction(sum(values[i] * x for i, x in f.items()), values[0])

    data = named.data
    physical = {o: [tuple(set(data.C[j]) for j in w) for w in rows] for o, rows in orders.items()}
    norm = sum(G[j][j] for j in data.C[0])
    D = [10 - Fraction(90 * G[j][j], norm) for j in range(len(G))]
    check(s, physical, data.E, D, val)


def formal():
    d = review_joint.Check()
    d.run()
    check(d.s, review_joint.orders, review_joint.N, [10 - 90 * t for t in review_joint.p], d.val)
    start = len(d.s.pos)
    pack.apply(d.s)
    assert min(d.val(f) for f in d.s.pos[start:]) >= 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    h33()
    formal()
