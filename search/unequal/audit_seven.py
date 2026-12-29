"""Reconstruct the ten partitions, check the Gram identifications and replay the arithmetic."""

import gzip
import json
from itertools import combinations_with_replacement, product

import seven_shadow as proof
from audit_five import expand, unique
from verify import residual


def partitions():
    for s in range(1, 8):
        for t in combinations_with_replacement(range(1, 8), 3):
            if s + sum(t) > 7 or min(t) + s < 3:
                continue
            if s == 1:
                assert t == (2, 2, 2)
                for masks in [(3,), (9,), (1, 2, 4)]:
                    yield s, t, masks
            else:
                yield s, t, ()


def named(s, t, masks):
    """Build the contacts from the complete lists of the three y and of x."""
    T = dict(y0=1, y1=1, y2=1)
    T.update({f"z{m}": 1 for m in masks})
    T["other"] = 10 - len(T)
    A = {"x": 1}
    if s > 1:
        A["common"] = s - 1
    A.update({f"d{i}": n for i, n in enumerate(t)})
    A["rest"] = 10 - sum(A.values())
    B = dict(b0=1, b1=1, b2=1, star=1, W=7)
    groups = T | A | B
    edges = {}

    def put(x, y, value):
        key = frozenset([x, y])
        assert key not in edges or edges[key] == value
        edges[key] = value

    for side in T, A, B:
        for i, j in product(side, repeat=2):
            put(i, j, 0)
    for i in range(3):
        targets = {"x", "common", f"d{i}", "star", f"b{(i+1)%3}", f"b{(i+2)%3}"}
        for h in A | B:
            put(f"y{i}", h, int(h in targets))
    for h in T | B:
        put("x", h, int(h.startswith("y") or h == "W"))
    for b in list(B)[:4]:
        if "common" in A:
            put("common", b, 0)
        for i in range(3):
            put(f"d{i}", b, int(b == f"b{i}"))
    if A["rest"] == 3:
        put("rest", "star", 1)
    for m in masks:
        for j, b in enumerate(list(B)[:4]):
            z = f"z{m}"
            put(z, b, (m >> j) & 1)
            if (m >> j) & 1:
                for a in A:
                    if edges.get(frozenset([a, b])) == 1:
                        put(z, a, 0)
    return groups, [[edges.get(frozenset([i, j])) for j in groups] for i in groups]


def check_entries(model, matrix):
    """Independently normalize all inner products of two allowed columns."""
    def expected(i, h, j, k):
        def label(tag, *orders):
            choices = (tuple(q[z] for z in order) for q in model.autos for order in orders)
            return tag, *min(choices)

        if h != k and matrix[h][k] == 0:
            return None
        if i == h and j == k:
            return label("p", (i,)) if i == j else label("u", (i, j), (j, i))
        if i == h or j == k:
            if h == k:
                return label("u", (i, j), (j, i))
            # Pull the bare vector onto the other vector's target.
            h = k = h if j == k else k
        if h == k:
            if matrix[i][j] == 1:
                return None
        elif (i == j and model.n[i] == 1) or 1 in (matrix[i][k], matrix[j][h]):
            return None
        return label("g", (i, h, j, k), (j, k, i, h))

    cols = [(i, h) for i in model.V for h in model.V if i == h or matrix[i][h] != 0]
    for x, y in product(cols, repeat=2):
        want = expected(*x, *y)
        row = model.gram(x, y)
        assert row == ({} if want is None else {model.ids[want]: 1}), (x, y, want)
    return len(cols) ** 2


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = list(proof.cases())
    assert sorted(case[1:] for case in cases) == sorted(partitions())
    with gzip.open(proof.FILE, "rt") as f:
        data = json.load(f, object_pairs_hook=unique)
    assert sorted(data) == sorted(case[0] for case in cases)
    count = 0
    for name, s, t, masks in cases:
        model = proof.Model(*proof.pattern(s, t, masks))
        sizes, matrix = named(s, t, masks)
        assert list(sizes.values()) == model.n
        assert [[model.adj(i, j) for j in model.V] for i in model.V] == matrix
        assert max(model.n) <= 7
        model.build()
        cert = data[name]
        r = expand(model, cert)
        c, v = residual(model, cert)
        assert [c] + [v.get(i, 0) for i in range(1, len(r))] == r
        upper = r[0] + 10 * sum(map(abs, r[1:]))
        assert upper < 0
        count += check_entries(model, matrix)
        print(name, upper)
    print(len(cases), "partitions,", count, "column pairs, matching integer residuals")


if __name__ == "__main__":
    main()
