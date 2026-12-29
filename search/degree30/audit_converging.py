"""Diagnostic for the last three tests on indefinite Hermitian examples."""

from itertools import combinations, product
import random

from verify_converging import Last


def check(tag):
    s = Last(tag)
    a = [0, 4, 5, *range(8, 15)]
    b = [3, 6, 7, *range(15, 22)]
    c = [1, 2, *range(22, 30)]
    rows = (a, b, c)
    edges = set(s.edges)

    def adjacent(i, j):
        return (min(i, j), max(i, j)) in edges

    def add(i, j):
        edges.add((min(i, j), max(i, j)))

    for i in range(7):
        add(8 + i, 2 if i < 3 else 3)
        add(15 + i, 1 if i < 3 else 0)
        add(8 + i, 15 + i % 3)
        add(8 + i, 18 + i % 4)
    for i in range(4):
        add(11 + i, 6 + i % 2)
        add(18 + i, 4 + i % 2)
    if tag != "0":
        add(18, 5)
    if tag == "both":
        add(19, 4)
        add(11, 7)
        add(12, 6)
    for j, p in enumerate(
        [(4, 8), (5, 9), (4, 10), (5, 11), (8, 12), (9, 13), (10, 14), (12, 14)], 22
    ):
        for i in p:
            add(i, j)
        for k in b[1:]:
            if not any(adjacent(i, k) for i in p):
                add(j, k)
    assert not any(
        adjacent(i, j) and adjacent(i, k) and adjacent(j, k) for i, j, k in product(*rows)
    )
    # Assign complex entries with prescribed
    # row and column sums by elimination along a spanning tree.
    rand = random.Random(23)
    mass = {}
    for row in rows:
        t = [rand.randint(83, 96) for _ in row[:-1]]
        t.append(900 - sum(t))
        mass.update({i: x / 100 for i, x in zip(row, t)})
    inner = {(i, i): mass[i] for i in mass}
    for left, right in combinations(rows, 2):
        part = left + right
        q = part[:1]
        parent = {}
        for i in q:
            for j in part:
                if j not in q and adjacent(i, j):
                    parent[j] = i
                    q.append(j)
        assert len(q) == 20

        def put(i, j, v):
            inner[i, j] = v
            inner[j, i] = v.conjugate()

        for i, j in product(left, right):
            if adjacent(i, j) and parent.get(i) != j and parent.get(j) != i:
                put(i, j, (rand.randrange(-4, 5) + 1j * rand.randrange(-3, 4)) / 13)
        for i in q[:0:-1]:
            put(i, parent[i], mass[i] - sum(inner.get((i, j), 0) for j in part if j != i))
        for i in part:
            assert abs(sum(inner.get((i, j), 0) for j in part) - 2 * mass[i]) < 1e-10

    def vec(name, k):
        def label(i):
            return k if i == 8 else i

        if not name:
            return [(i, 1) for i in a]
        i = label(name[0])
        if len(name) == 1:
            return [(i, 1)]
        m = name[1]
        targets = rows[-m - 1] if m < 0 else [label(m)]
        return [(j, inner[j, i] / mass[j]) for j in targets if (j, i) in inner]

    def dot(v, w):
        return sum(x.conjugate() * y * inner.get((i, j), 0) for i, x in v for j, y in w).real

    xs = [0] * len(s.ids)
    xs[0] = 1
    groups = {}
    for side, row in enumerate(rows):
        for k in row[len(s.fixed[side]) :]:
            pat = tuple(i for i in range(8) if adjacent(k, i))
            assert pat in list(s.patterns(side))
            groups.setdefault((side, pat), []).append(k)
    for name, i in s.ids.items():
        if not i:
            continue
        side, pat, v, w = name
        bank = [None] if side is None else groups.get((side, pat), [])
        xs[i] = sum(dot(vec(v, k), vec(w, k)) if v or w else 1 for k in bank)

    def value(f):
        return sum(xs[i] * x for i, x in f.items())

    err = max(abs(value(row)) for row in s.eq)
    # Reconstruct each block from vectors, including repeated pattern blocks.
    blocks = []
    for (side, pat), bank in [((None, ()), [None]), *groups.items()]:
        base = s.base[:] if side is None else [v for v in s.base if len(v) < 2 or v[1] < 0]
        if side is not None:
            base.extend([(8,)] + [(8, -1 - i) for i in range(3) if side != i])
            for i in pat:
                base.extend([(8, i), (i, 8)])
        base = [v for v in base if len(v) < 2 or v[1] >= 0 or (v[0], -1 - v[1]) not in s.closed]
        mat = [[sum(dot(vec(v, k), vec(w, k)) for k in bank) for v in base] for w in base]
        blocks.append(mat)
    used = set()
    for block in s.blocks:
        if not value(block[0][0]):
            continue
        err1, j = min(
            (
                max(
                    abs(value(f) - mat[i][j])
                    for i, row in enumerate(block)
                    for j, f in enumerate(row)
                ),
                z,
            )
            for z, mat in enumerate(blocks)
            if len(mat) == len(block)
        )
        err = max(err, err1)
        used.add(j)
    assert err < 1e-8 and len(used) == len(blocks)
    print(tag, len(s.eq), len(used), err)


if __name__ == "__main__":
    for tag in ("0", "1", "both"):
        check(tag)
