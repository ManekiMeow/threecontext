"""Audit the local six-between-tens certificates, including all grouped conditions."""

import gzip
import json
from collections import Counter
from itertools import combinations, product
from math import gcd

import six_across as proof
from audit_five import expand, unique
from audit_seven import check_entries


def partitions():
    """Distribute all ten A positions, then apply minimum degrees."""
    for m in (3, 4):
        for t in product(range(1, 10), repeat=m):
            if tuple(sorted(t)) != t:
                continue
            for s in range(1, 11 - sum(t)):
                e = 10 - sum(t) - s
                d = t + (0,) * (4 - m)
                if min(s + min(d), e + min(d)) < 3:
                    continue
                split = (s, t) in ((1, (2, 2, 2, 2)), (2, (1, 1, 2, 2)))
                for k in (range(3, 7) if s == 1 else range(1, 3)) if split else (0,):
                    yield m, s, t, k


def contacts(m, s, t, k):
    """Use maximality and the four Y lists to recover the cells."""
    T = {f"y{i}": 1 for i in range(4)}
    if k:
        T["marked"] = k
    T["rest"] = 7 - k
    A = {"x": 1}
    if s > 1:
        A["common"] = s - 1
    A.update({f"d{i}": t[i] for i in range(m)})
    A["E"] = 10 - sum(A.values())
    B = {f"b{i}": 1 for i in range(4)}
    U = set(B)
    B["W"] = 6
    groups = T | A | B
    edges = {}

    def put(x, y, value):
        key = frozenset((x, y))
        assert edges.get(key, value) == value
        edges[key] = value

    for side in T, A, B:
        for i, j in product(side, repeat=2):
            put(i, j, 0)
    for y, h in zip(list(T)[:4], range(4)):
        seen = U - ({f"b{h}"} if h < m else set())
        for b in B:
            put(y, b, int(b in seen))
        for a in A:
            if a == "E":
                put(y, a, 0)
            else:
                hit = {f"b{a[1]}"} if a.startswith("d") else set()
                put(y, a, int(seen.isdisjoint(hit)))
                for b in U:
                    put(a, b, int(b in hit))
    for b in U:
        need = 3 - sum(A[a] for a in A if a != "E" and edges[frozenset((a, b))])
        assert need <= A["E"]
        if need == A["E"]:
            put("E", b, 1)
    put("x", "W", 1)
    put("x", "rest", 0)
    if k:
        a = "E" if s == 1 else "common"
        assert A[a] == 1
        put("x", "marked", 0)
        put(a, "marked", 1)
        put(a, "rest", 0)
        for b in U:
            if edges.get(frozenset((a, b))):
                put("marked", b, 0)
    return list(groups.values()), [
        [edges.get(frozenset((x, y))) for y in groups] for x in groups
    ]


def linear(terms):
    out = Counter()
    for weight, row in terms:
        for i, value in row.items():
            out[i] += weight * value
    return {i: x for i, x in out.items() if x}


def normalize(rows, eq=False):
    for row in rows:
        if row:
            d = gcd(*row.values())
            if eq and row[min(row)] < 0:
                d = -d
            yield tuple(sorted((i, x // d) for i, x in row.items()))


def conditions(z, sizes, matrix, *, limit=7, extra=False, order=(11, 10, 10)):
    """Check all scalar tests and trace blocks, and identify the Gram congruences."""
    V = range(len(sizes))
    assert sizes == z.n and max(sizes) <= limit <= 10
    assert [sum(sizes[i] for i in C) for C in z.C] == list(order)
    assert [i for C in z.C for i in C] == list(V)
    assert matrix == [[z.adj(i, j) for j in V] for i in V]
    perms = set(map(tuple, z.autos))
    assert {tuple(p[q[i]] for i in V) for p in perms for q in perms} == perms
    for p in perms:
        assert {frozenset(p[i] for i in C) for C in z.C} == set(map(frozenset, z.C))
        assert [sizes[p[i]] for i in V] == sizes
        assert [[matrix[p[i]][p[j]] for j in V] for i in V] == matrix
    checked = check_entries(z, matrix)
    cols = [(i, i) for i in V] + [(i, h) for h in V for i in V if matrix[i][h] != 0]
    G = {(x, y): z.gram(x, y) for x in cols for y in cols}
    p = [G[(i, i), (i, i)] for i in V]
    equations = []
    pos = [linear([(sizes[i], z.one), (-9, p[i])]) for i in V]
    for C in z.C:
        equations.append(linear([(-1, z.one)] + [(1, p[i]) for i in C]))
        for h in V:
            if h in C:
                continue
            for x in cols:
                equations.append(
                    linear(
                        [(1, G[x, (h, h)])]
                        + [(-1, G[x, y]) for y in cols if y[0] in C and y[1] == h]
                    )
                )
        B, T = [D for D in z.C if D != C]
        for r in range(2, len(C)):
            for chosen in combinations(C, r):
                n = sum(sizes[i] for i in chosen)
                left, right = [
                    [x for x in cols if x[0] in chosen and x[1] in D] for D in (B, T)
                ]
                pos.append(
                    linear(
                        [(n - 1, p[i]) for i in chosen]
                        + [(-8, G[x, y]) for x in left for y in right]
                    )
                )
    assert set(normalize(equations, True)) == set(normalize(z.eq, True))
    assert set(normalize(pos)) == set(normalize(z.pos))
    traces = [i for i in V if sizes[i] > 1]
    restricted = 1 if len(perms) == 1 else 2 + int(extra)
    for i, block in zip(traces, z.blocks[restricted:], strict=True):
        targets = [i] + [h for h in V if matrix[i][h] != 0]
        assert len(block) == len(targets)
        for a, h in enumerate(targets):
            for b, k in enumerate(targets):
                factors = [(-1, G[(i, h), (i, k)])]
                if not a and not b:
                    factors.append((sizes[i], p[i]))
                elif not a or not b or a == b:
                    key = min((q[i], q[targets[max(a, b)]]) for q in perms)
                    factors.append((1, {z.ids[("tr", *key)]: 1}))
                assert linear(factors) == block[a][b]
    if restricted == 1:
        # Without a transposition the generator keeps a principal submatrix.
        found = []
        block = z.blocks[0]
        for x in cols:
            j = len(found)
            if G[x, x] == block[j][j] and all(
                G[x, y] == block[j][k] for k, y in enumerate(found)
            ):
                found.append(x)
                if len(found) == len(block):
                    break
        assert len(found) == len(block)
        return checked
    # Each restricted Gram must be a principal submatrix of the complete
    # list of differences or sums. No assumption on deleted dependencies.
    flip = next(q for q in z.autos if q != list(V) and all(q[q[i]] == i for i in V))

    def entry(x, y):
        return linear((a * b, G[i, j]) for a, i in x for b, j in y)

    for mode, block in enumerate(z.blocks[:restricted]):
        if mode == 2:
            flip = z.autos[2]
            assert all(flip[flip[i]] == i for i in V)
        found = []
        for i, h in cols:
            if mode == 1:
                terms = Counter((q[i], q[h]) for q in perms)
                v = [(a, y) for y, a in terms.items()]
            else:
                v = [(1, (i, h)), (-1, (flip[i], flip[h]))]
            j = len(found)
            if entry(v, v) == linear([(1, block[j][j])]) and all(
                entry(v, w) == linear([(1, block[j][k])]) for k, w in enumerate(found)
            ):
                found.append(v)
                if len(found) == len(block):
                    break
        assert len(found) == len(block)
    return checked


def main():
    from verify import residual

    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = list(proof.cases())
    assert sorted(case[1:] for case in cases) == sorted(partitions())
    with gzip.open(proof.FILE, "rt") as f:
        data = json.load(f, object_pairs_hook=unique)
    values = []
    checked = 0
    for name, m, s, t, k in cases:
        model = proof.system(m, s, t, k)
        checked += conditions(model, *contacts(m, s, t, k))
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
