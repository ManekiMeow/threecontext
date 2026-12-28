"""Gram and integer cuts on the counts and probabilities of degree classes."""

from collections import defaultdict
from unequal import total, Form
from joint_spectral import pair, root


def rows(s, mode="full"):
    shape = s.context_sizes
    gram = defaultdict(Form)
    centre = defaultdict(Form)

    def label(order, home, d):
        side = order[home]
        if [x for x in order if x != side] != sorted({0, 1, 2} - {side}):
            d = d[::-1]
        if mode == "side":
            d = tuple(max(2, min(k, 4)) for k in d)
        return (side, d)

    def add(i, j, r, x, y, z, w, fac):
        for k, l, u in ((0, 0, r), (0, 1, y), (1, 0, x), (1, 1, z)):
            gram[(i, k), (j, l)].add(u, fac)
        centre[i, j].add(10 * w - z, fac)

    for x, a in enumerate(shape):
        for y in range(x, 3):
            dest = int(x != y)
            order = (x, y, 3 - x - y) if dest else (x, *sorted({0, 1, 2} - {x}))
            o = tuple(shape[i] for i in order)
            v = s.views[o]
            factor = a * (shape[y] - int(not dest))
            for p in v.rows(dest):
                i = label(order, 0, p.degree())
                j = label(order, dest, p.degree(1))
                u, t, w = p.g[1][1], p.g[2][2], p.g[1][2]
                z = pair(s, o, p, "product")
                add(i, j, p.r, u, t, z, w, factor)
                if dest:
                    add(j, i, p.r, t, u, z, w, factor)
            if dest:
                continue
            for d in sorted({p.degree() for p in v.rows(0)}):
                i = label(order, 0, d)
                r, t, h = [root(s, o, d, name) for name in ("r", "t", "second")]
                add(i, i, r, t, t, h, t, a)
                for k, entry in enumerate((r, t)):
                    gram[(i, k), None].add(entry, a)
                    gram[None, (i, k)].add(entry, a)
    gram[None, None] = s.one
    return gram, centre


def apply(s, mode="full"):
    if mode not in ("full", "side"):
        raise ValueError(mode)
    gram, centre = rows(s, mode)
    keys = sorted({i for i, j in centre})
    keep = []
    for i in range(3):
        ks = [k for k in keys if k[0] == i]
        keep.extend(ks[:-1])
    indices = [None] + [(k, b) for k in keep for b in (0, 1)]

    def symmetric(table, keys):
        block = [[table[i, j] for j in keys] for i in keys]
        for j in range(len(block)):
            for i in range(j):
                block[j][i] = block[i][j]
        return block

    s.blocks.append(symmetric(gram, indices))
    if keep:
        s.blocks.append(symmetric(centre, keep))
    for i, n in enumerate(s.context_sizes):
        ks = [k for k in keys if k[0] == i]
        groups = {(k,) for k in ks}
        for axis in (0, 1):
            for degree in sorted({d[axis] for _, d in ks}):
                groups.add(tuple(k for k in ks if k[1][axis] == degree))
        groups.add(tuple(k for k in ks if min(k[1]) <= 2))
        for group in sorted(groups):
            if not group or len(group) == len(ks):
                continue
            freq = total(gram[None, (k, 0)] for k in group)
            second = total(gram[(k, 0), (j, 0)] for k in group for j in group)
            for m in range(1, n):
                s.pos.append(second - (2 * m + 1) * freq + (m * (m + 1)) * s.one)
