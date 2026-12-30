"""Gram sums over two distinct endpoints in the same context. See JOINT_SAME.md."""

from collections import defaultdict

from joint_endpoint import neighbors
from unequal import Form


def build(s, o, group=lambda d: d, threshold=0):
    """Sources A, endpoint pair y,z in T, filter sources by degree towards B."""
    a, t, b = o
    raw = defaultdict(Form)
    keys = set()

    def add(left, right, row, scale):
        keys.update((left, right))
        if left <= right:
            raw[left, right].add(row, scale)

    for p in s.views[t, a, b].rows(0):
        if not p.counts[1][2] or sum(p.counts[2]) > b - threshold:
            continue
        endpoint = {}
        for h in range(2):
            for j, index in enumerate((0, h + 1, 2 - h)):
                endpoint[h + 1, group(p.degree(h)), j] = index
        for u, i in endpoint.items():
            for v, j in endpoint.items():
                add(u, v, p.g[i][j], t * (t - 1))

    for p in s.views[o].rows(1):
        k, l = p.degree()
        if not p.edges or l < threshold or k < 2:
            continue
        tag, d = group(p.degree(1)), group(p.degree())
        # y is fixed, z runs over all other neighbors in T.
        w = k - 1
        g = p.g
        X, Y, E = g[1][1], g[2][2], g[1][2]
        M = p.inner([0], p.neighbours(1))
        N = p.inner([0], p.neighbours(2))
        Q = M - Y
        R = X - E
        Z = Form()
        rows = [
            [w * g[0][0], w * X, w * M, w * N, w * X, w * X, w * Y, Q, w * E, R],
            [w * Y, w * E, w * Y, Z, w * E, Z, w * Y, Z, w * E, Z],
            [Q, R, Q, Z, R, Z, Z, Q, Z, R],
        ]
        for j, row in enumerate(rows):
            for h, val in enumerate(row):
                add((1, tag, j), (3, d, h), val, a * t)
                add((2, tag, j), (3, d, h ^ int(h >= 6)), val, a * t)

    for p in s.views[o].rows(0):
        if p.degree()[1] < threshold:
            continue
        for other in (0, 1):
            if p.degree(other)[1] < threshold:
                continue
            m = p.counts[1][2] if other else p.degree()[0]
            if m < 2:
                continue
            scale = a * (a - 1) if other else a
            first, second = group(p.degree()), group(p.degree(other))

            def columns(i, p=p, other=other):
                T, B = neighbors(p, 1, i), neighbors(p, 2, i)
                P = p.proj(i, 1)
                U = [p.cell(1, 3)] if other else T
                V = [p.projections[i, 1, 3]] if other else P
                return [[0], [1 + i], T, B, P, p.proj(i, 2), U, U, V, V]

            left, right = columns(0), columns(other)
            for i, L in enumerate(left):
                for j, R in enumerate(right):
                    if (first, i) > (second, j):
                        continue
                    if min(i, j) >= 6 and (i - j) % 2:
                        continue
                    factor = (m if max(i, j) < 6 else 1) * (m - 1)
                    add((3, first, i), (3, second, j), p.inner(L, R), factor * scale)
    labels = sorted(keys)
    return labels, [[raw[min(i, j), max(i, j)] for j in labels] for i in labels]


def split(labels, matrix):
    """Fixed sum and difference columns under y,z interchange."""
    index = {x: i for i, x in enumerate(labels)}
    plus, minus = [], []
    for i, (side, d, j) in enumerate(labels):
        if side < 3:
            h = index[3 - side, d, j]
        elif j >= 6:
            h = index[side, d, j ^ 1]
        else:
            h = i
        if h == i:
            plus.append([(i, 1)])
        elif i < h:
            plus.append([(i, 1), (h, 1)])
            minus.append([(i, 1), (h, -1)])
    for name, cols in (("plus", plus), ("minus", minus)):
        if not cols:
            continue

        def entry(I, J):
            out = Form()
            for i, u in I:
                for j, v in J:
                    out.add(matrix[i][j], u * v)
            return out

        yield name, [[entry(I, J) for J in cols] for I in cols]


def apply(s, *, full=False, threshold=0):
    group = (lambda d: d) if full else (lambda d: (d[0] >= 4, d[1] >= 4))
    for o in sorted(s.views):
        labels, block = build(s, o, group, threshold)
        if any(side == 3 for side, _, _ in labels):
            s.blocks.extend(matrix for _, matrix in split(labels, block))
