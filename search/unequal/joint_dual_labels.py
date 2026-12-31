"""Orthogonalize both partner contexts with reciprocal simplex labels.

Usage with unequal.build(..., twice=True). block returns partner keys, matrix.
Set missed to use noncontacts of the root in B, otherwise its contacts.
No additional variables. All coefficients are integers.
"""

from collections import defaultdict
from math import lcm

from joint_refine import marks
from unequal import Form, total


def block(s, o, d, missed, p=1, q=1, refine=False):
    from twice import root

    a, b, c = o
    v, exchanged = s.views[o], s.views[a, c, b]
    m = b - d[0] if missed else d[0]
    assert p > 0 and q > 0 and m > 0
    n, k = len(s.ids), len(v.blocks)
    root(v, d, exchanged)
    top = v.blocks[k]
    del v.blocks[k:]
    assert n == len(s.ids), "Second projections required"

    # Prepend psi. All context projections fix psi.
    state = [total(t.g[0][0] for t in v.rows(0, d))]
    state.extend(top[j][j] for j in (0, 1, 2, 0, 0, 1, 2, 0))
    lead = [state] + [[state[i + 1], *row[:8]] for i, row in enumerate(top[:8])]

    data = defaultdict(lambda: [Form() for _ in range(9)])
    for side, view, size in ((0, v, a - 1), (1, exchanged, c)):
        order = (0, 2, 1, 4, 3, 6, 5, 7) if side else range(8)
        for t in view.rows(side, d[::-1] if side else d):
            cells = t.counts[1 + side]
            h = cells[1 if missed else 2]
            if not h:
                continue
            key = (side, h, cells[2 if missed else 1]) if refine else (side, h)
            y = list(marks(t, side))
            data[key][0].add(y[-1], size)
            for i, j in enumerate(order, 1):
                data[key][i].add(y[j], size)

    keys = sorted(data)
    mat = [[Form() for _ in range(11 + len(keys))] for _ in range(11 + len(keys))]
    for i, row in enumerate(lead):
        mat[i][:9] = row
    if m > 1:
        mat[9][9] = (m - 1) * (lead[0][0] - lead[2][2] if missed else lead[2][2])
        mat[9][10] = mat[10][9] = (m - 1) * lead[0][3 if missed else 1]
        t = 7 if missed else 4
        mat[10][10] = (m - 1) * lead[t][t]

    for j, key in enumerate(keys, 11):
        side, h = key[:2]
        D, N = (p, q) if side else (q, p)
        y = data[key]
        for i, value in enumerate(y):
            mat[j][i] = mat[i][j] = (h * D) * value
        if h < m:
            mat[j][9] = mat[9][j] = (N * (m - h)) * (y[0] - y[2] if missed else y[2])
            mat[j][10] = mat[10][j] = (N * (m - h)) * y[7 if missed else 4]
        mat[j][j] = (h * h * D * D + h * (m - h) * N * N) * y[0]
    return keys, mat


def partial(s, o, d, missed, p=1, q=1, refine=False):
    a, b, c = o
    m = b - d[0] if missed else d[0]
    keys, mat = block(s, o, d, missed, p, q, refine)
    if missed:
        edges = [t for t in s.views[a, c, b].rows(1, d[::-1]) if t.edges]
        den = lcm(*(t.degree(1)[1] for t in edges))
        floor = c * total((den // t.degree(1)[1]) * t.g[2][2] for t in edges)
        energy = b * total(
            t.inner([u], [u])
            for t in s.views[o].rows(1, d)
            if (2, 3) in t.cells
            for u in [t.projections[1, 2, 3]]
        )
    else:
        den = m
        floor = mat[1][1]
        w = s.views[b, a, c]
        energy = b * total(
            w.energy[t.counts] for t in w.rows(1) if t.edges and t.degree(1) == d
        )
    out = [
        [den * v for j, v in enumerate(row) if j != 10]
        for i, row in enumerate(mat)
        if i != 10
    ]
    out[9][9] = out[9][9] - m * (den * energy - floor)
    return keys, out


def centered(s, blocks, o, d, p=1, q=1, refine=False):
    """Use blocks=joint_simplex.apply(s) with paths=True."""
    m = d[0]
    assert m >= 2
    den = lcm(*range(1, m + 1))
    keys, mat = block(s, o, d, False, p, q, refine)
    labels, P = blocks[o, d, "paths"]
    tags, Y = blocks[o, d, "spread"]
    assert tags[0] == 2
    residual = Y[0][0]
    for i, g in enumerate(labels[2:], 2):
        _, h, kind = g
        if not kind:
            continue
        j = tags.index(g)
        residual = residual - Y[j][j] + (den // h * (m - h)) * P[i][i]
    out = [
        [den * v for j, v in enumerate(row) if j != 10]
        for i, row in enumerate(mat)
        if i != 10
    ]
    out[9][9] = residual
    return keys, out


def apply(
    s, *, refine=False, scales=((1, 1),), variants=("base", "partial"), selected=None
):
    """Add masks of size at least two. Optionally select specific (o,d,missed) keys."""
    old = len(s.ids)
    tests = {"base": block, "partial": partial}
    for o, v in sorted(s.views.items()):
        for d in sorted({t.degree() for t in v.rows(0)}):
            for missed in (False, True):
                if (o[1] - d[0] if missed else d[0]) < 2:
                    continue
                if selected is not None and (o, d, missed) not in selected:
                    continue
                for p, q in scales:
                    for name in variants:
                        keys, mat = tests[name](s, o, d, missed, p, q, refine)
                        if keys:
                            s.blocks.append(mat)
    if old != len(s.ids):
        raise ValueError("Missing second projections")
