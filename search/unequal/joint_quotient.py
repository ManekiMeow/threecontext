"""Projection products of centered classes, with the nonedge sums resolved.

This is optional. Call after joint_incidence.apply(s). All new variables
are at most one in modulus. See JOINT_QUOTIENT.md.
"""

from collections import defaultdict

from joint_spectral import bounds, degrees, pair, reversed_root, root
from unequal import Form, total


def clip(mode, d):
    if mode == "side":
        return tuple(max(2, min(k, 4)) for k in d)
    if mode != "full":
        raise ValueError(mode)
    return d


def reverse(o):
    a, b, c = o
    return b, a, c


def cross(s, mode, o, groups):
    """Three inner products of differently projected classes across A and B.

    (B W_A, A W_B), (C W_A, A W_B), (B W_A, C W_B).
    Reverse the roots to keep the first product and exchange the other two.
    """
    left, right = groups[o], groups[reverse(o)]
    out = {}
    for d in left[:-1]:
        for h in right[:-1]:
            values = []
            for k, other in enumerate((0, 2, 1)):
                label = min((o, d, h, k), (reverse(o), h, d, other))
                values.append(25 * s.var("quotient", mode, *label))
            out[d, h] = values
    # Sum of classes in one context is zero. Apply this first to the
    # columns and then to the rows, also filling the bottom right corner.
    for d in left[:-1]:
        out[d, right[-1]] = [
            -1 * total(out[d, h][i] for h in right[:-1]) for i in range(3)
        ]
    for h in right:
        out[left[-1], h] = [
            -1 * total(out[d, h][i] for d in left[:-1]) for i in range(3)
        ]
    return out


def resolve(s, mode, o, groups, mixed):
    """Split the state column of N according to the partner degree."""
    a, b, _ = o
    view = s.views[o]
    # Add back the centering term on all pairs and subtract edge products.
    offsets = defaultdict(lambda: [Form() for _ in range(3)])
    state = defaultdict(lambda: [Form(), Form()])
    for p in view.rows(1):
        d, h = p.degree(), p.degree(1)
        key = clip(mode, d), clip(mode, h)
        prod = pair(s, o, p, "product")
        for z in offsets[key]:
            z.add(prod, a * b)
        if p.edges:
            G = s.incidence_edges[o, d, h]
            for z, x in zip(offsets[key], (G[1][0] - G[1][2], -1 * G[1][3], G[1][4])):
                z.add(x, -a * b)
        else:
            r, rw = state[key]
            r.add(prod, a * b)
            rw.add(p.inner([2], p.proj(0, 2)), 10 * a * b)

    for d in groups[o]:
        # Incidence sums over the partners and averages over the root.
        tables = [s.incidence_N[o, t] for t in degrees(view) if clip(mode, t) == d]
        N = [[a * total(v[i][j] for v in tables) for j in range(5)] for i in range(5)]
        cols = (0, 2, 3, 4)
        vectors = []
        for h in groups[reverse(o)]:
            k = d, h
            ab, ac, cb = (x + y for x, y in zip(mixed[k], offsets[k]))
            if k not in state:
                s.eq.extend([ab, ac, cb])
                continue
            r, rw = state[k]
            vectors.append([rw, -1 * ab, rw - ac, cb, r])
        for i, j in enumerate((*cols, 1)):
            s.eq.append(N[j][1] - total(z[i] for z in vectors))
        if len(vectors) <= 1:
            continue
        block = [
            [N[i][j] for j in cols] + [z[k] for z in vectors]
            for k, i in enumerate(cols)
        ]
        for k, vec in enumerate(vectors):
            block.append(
                vec[:4] + [vec[4] if k == j else Form() for j in range(len(vectors))]
            )
        s.blocks.append(block)


def complete(s, mode, groups, mixed):
    """Use all three projections of every class together in two Gram tests."""
    shape = s.context_sizes

    def order(x):
        return x, *sorted({0, 1, 2} - {x})

    def sizes(p):
        return tuple(shape[i] for i in p)

    def label(p, side, d):
        x = p[side]
        if [k for k in p if k != x] != sorted({0, 1, 2} - {x}):
            d = d[::-1]
        return x, clip(mode, d)

    keep = [(x, d) for x in range(3) for d in groups[sizes(order(x))][:-1]]
    if not keep:
        return
    table = defaultdict(Form)

    def include(p, i, j, vals, weight, subtract):
        if i not in keep or j not in keep:
            return
        for x, row in zip(p, vals):
            for y, val in zip(p, row):
                if val is not None:
                    table[i, x, j, y].add(val - subtract, weight)

    for x, a in enumerate(shape):
        p = order(x)
        o = sizes(p)
        view = s.views[o]
        for d in degrees(view):
            i = label(p, 0, d)
            t = 10 * root(s, o, d, "t")
            u = 10 * root(s, o, d, "w")
            v = 10 * root(s, *reversed_root(o, d), "w")
            values = [[t, u, v], [u, u, Form()], [v, Form(), v]]
            include(p, i, i, values, a, root(s, o, d, "second"))
        for q in view.rows(0):
            i, j = (label(p, 0, q.degree(t)) for t in (0, 1))
            L = ([1], q.proj(0, 1), q.proj(0, 2))
            R = ([2], q.proj(1, 1), q.proj(1, 2))
            values = [[10 * q.inner(l, r) for r in R] for l in L]
            include(p, i, j, values, a * (a - 1), pair(s, o, q, "product"))
        for y in range(x + 1, 3):
            p = x, y, 3 - x - y
            o = sizes(p)
            for q in s.views[o].rows(1):
                i, j = (label(p, k, q.degree(k)) for k in (0, 1))
                u = 10 * q.g[1][2]
                w = 10 * q.inner([2], q.proj(0, 2))
                values = [[u, u, w], [None, u, None], [None, w, w]]
                include(p, i, j, values, a * shape[y], pair(s, o, q, "product"))
            for (d, h), (ab, ac, cb) in mixed[o].items():
                i, j = label(p, 0, d), label(p, 1, h)
                table[i, y, j, x] = ab
                table[i, p[2], j, x] = ac
                table[i, y, j, p[2]] = cb

    def entry(left, right):
        i, x = left
        j, y = right
        return table[i, x, j, y] if left <= right else table[j, y, i, x]

    columns = [(u, x) for u in keep for x in range(3)]
    block = [[entry(i, j) for j in columns] for i in columns]
    high, _ = bounds(shape)
    s.blocks.append(block)
    s.blocks.append(
        [
            [
                ((high if x == y else 0) - 20) * value
                for (_, y), value in zip(columns, row)
            ]
            for (_, x), row in zip(columns, block)
        ]
    )


def apply(s, mode="full"):
    """Add the optional lift after incidence. No prior population calls needed."""
    groups = {
        o: sorted({clip(mode, d) for d in degrees(v)}) for o, v in s.views.items()
    }
    if not all(groups.values()):
        raise ValueError("A context needs at least one degree class")
    mixed = {o: cross(s, mode, o, groups) for o in s.views}
    for o in s.views:
        resolve(s, mode, o, groups, mixed[o])
    complete(s, mode, groups, mixed)
