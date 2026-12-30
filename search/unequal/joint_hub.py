"""Gram matrices on a center and degree groups of both its neighbor lists."""

from collections import defaultdict
from itertools import product

from unequal import Form, total


def around(p, j, side):
    """Indices for the sum of neighbors of mark j in the indicated context."""
    out = [i for i, (k, m) in enumerate(p.cells, 3) if side == k and m & (1 << j)]
    if p.edges and p.colours[1 - j] == side:
        out.append(2 - j)
    return out


def build(s, o, group=lambda d: d, global_sums=True):
    """Return labels and 10 times the sum over centers x of the real Gram."""
    a = o[0]
    G = defaultdict(Form)
    keys = set()
    modes = (0, 1) if global_sums else (0,)

    def put(left, right, row, factor):
        if left <= right:
            keys.add(left)
            keys.add(right)
            G[left, right].add(row, factor)

    def centre(p, swap=False):
        k = 2 if swap else 1
        d = p.degree()[::-1] if swap else p.degree()
        return [
            ((0, d, i), v)
            for i, v in enumerate(([0], [1], p.neighbours(k), p.neighbours(3 - k)))
        ]

    # Root-root products. Use a dummy distinct partner in A.
    for p in s.views[o].rows(0):
        cols = centre(p)
        for (u, l), (v, r) in product(cols, repeat=2):
            put(u, v, p.inner(l, r), a)

    # Root-partner products. All four root vectors project to f_x on x.
    for r in (1, 2):
        for p in s.views[a, o[r], o[3 - r]].rows(1):
            h = group(p.degree(1))
            right = ([0], [2], around(p, 1, 0), around(p, 1, 2), [1])
            for u, l in centre(p, r == 2):
                for mode in modes:
                    if not mode and not p.edges:
                        continue
                    for j, v in enumerate(right):
                        put(u, (r + 2 * mode, h, j), p.inner(l, v), a * o[r])
                    if not mode:
                        put(u, (r, h, 5), p.g[1][2], a * o[r])

    # Partner-partner products, grouping centers into their joint cell.
    def partners(p, r, t, factor, same=False):
        cross = r != t
        side = 1 + int(cross)
        k = 0 if same else 1

        def label(j):
            d = p.degree(j)
            return group(d[::-1] if cross else d)

        h, g = label(0), label(k)
        for left, right in product(modes, repeat=2):
            need = (0 if left else 1) | (0 if right else 1 << k)
            if need:
                bits = [
                    m for m in (1, 2, 3) if (m & need) == need and p.counts[side][m - 1]
                ]
                size = sum(p.counts[side][m - 1] for m in bits)
                if not size:
                    continue
                event = [p.cell(side, m) for m in bits]
            else:
                size = a
                bits = []
                event = [0]

            def columns(j, mode, event=event, bits=bits):
                other = 1 - j if cross else 2
                out = [[0], [1 + j], around(p, j, side), around(p, j, other), event]
                if not mode:
                    out.append([p.projections[j, side, m] for m in bits])
                return out

            lcols = columns(0, left)
            rcols = columns(k, right)
            for i, l in enumerate(lcols):
                for j, v in enumerate(rcols):
                    u = (r + 2 * left, h, i)
                    w = (t + 2 * right, g, j)
                    if u <= w:
                        mult = size if max(i, j) < 4 else 1
                        put(u, w, p.inner(l, v), factor * mult)

    for r, t in product((1, 2), repeat=2):
        if r == t:
            for p in s.views[o[r], a, o[3 - r]].rows(0):
                partners(p, r, t, o[r], same=True)
                partners(p, r, t, o[r] * (o[r] - 1))
        else:
            for p in s.views[o[r], o[t], a].rows(1):
                partners(p, r, t, o[r] * o[t])
    labels = sorted(keys)
    return labels, [[G[min(u, w), max(u, w)] for w in labels] for u in labels]


def relations(labels, block):
    """Pair exact column dependencies against each column separately."""
    for side in (1, 2):
        for col, target, by_degree in [
            (0, 0, True),
            (1, side + 1, False),
            (4, 1, True),
            (5, 1, False),
        ]:
            weights = []
            for r, d, j in labels:
                if r == side and j == col:
                    weights.append(1)
                elif not r and j == target:
                    weights.append(-d[side - 1] if by_degree else -1)
                else:
                    weights.append(0)
            for v, row in zip(labels, block, strict=True):
                yield (
                    (side, col, v),
                    total(k * z for k, z in zip(weights, row, strict=True) if k),
                )


def apply(s, *, full=False, global_sums=True):
    def group(d):
        return d if full else (d[0] >= 4, d[1] >= 4)

    for o in sorted(s.views):
        if o[1] > o[2]:
            continue
        labels, block = build(s, o, group, global_sums)
        s.eq.extend(row for _, row in relations(labels, block))
        s.blocks.append(block)


def compact(labels, block):
    """Keep both flags on neighbors and only the incoming flag on whole classes."""
    groups = defaultdict(list)
    for i, (side, d, slot) in enumerate(labels):
        if side > 2:
            d = d[:1]
        # Omit baseline counts, vectors and center projections.
        if side and not any(d) and slot in (0, 1, 4, 5):
            continue
        groups[side, d, slot].append(i)
    return [
        [total(block[i][j] for i in rows for j in cols) for cols in groups.values()]
        for rows in groups.values()
    ]


def reduced(s):
    """A smaller test with whole-class sums. Its Gram is a fixed congruence."""
    for o in sorted(s.views):
        if o[1] > o[2]:
            continue
        labels, block = build(s, o, group=lambda d: (d[0] >= 4, d[1] >= 4))
        s.eq.extend(row for _, row in relations(labels, block))
        s.blocks.append(compact(labels, block))
