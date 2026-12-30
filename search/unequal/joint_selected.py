"""Signed matching tests with the projected endpoints retained. See JOINT_SELECTED.md."""

from collections import defaultdict
from functools import cache

from joint_harmonic import kernel
from joint_terminal_projection import _diagonal, _entries
from unequal import Form


@cache
def weights(j, n, d, e, h):
    """Signed matching sum and signed sum through one fixed endpoint in each cell."""
    if j < 1:
        raise ValueError(j)
    w = kernel(j, n, d, e, h)
    outside = n - d - e + h
    same = kernel(j - 1, n - 2, d - 1, e - 1, h - 1) if h and outside else 0
    diff = kernel(j - 1, n - 2, d - 1, e - 1, h) if d > h and e > h else 0
    return w, (outside * same, -(e - h) * diff, -(d - h) * diff, h * same)


def products(g, common, j, n, d, e, h):
    """First five fixed columns, then state on selected, event on selected, state on all."""
    w, (a, l, r, u) = weights(j, n, d, e, h)
    if not any((w, a, l, r, u)):
        return None
    if common is None:
        common = [[Form() for _ in range(5)] for _ in range(5)]
    result = [[w * v for v in row] for row in g]

    # The complete endpoint sum paired against fixed columns on the left.
    def all_vertices(a1, a2, a3, a4):
        return u * a1 + (l - u) * a2 + (r - u) * a3 + (a - l - r + u) * a4

    m, t = g[2][0], g[1][0]
    own_left = (m, t, m, Form(), t)
    m, t = g[0][2], g[0][1]
    own_right = (m, t, m, Form(), t)
    for i in range(5):
        result[i].extend(
            r * g[i][k] + (a - r) * common[i][q] for q, k in enumerate((2, 4))
        )
        result[i].append(all_vertices(g[i][0], own_left[i], g[i][2], common[i][0]))
    for q, k in enumerate((2, 4)):
        row = [l * g[k][i] + (a - l) * common[q][i] for i in range(5)]
        row.extend(a * common[q][i] for i in range(2))
        row.append(row[0])
        result.append(row)
    row = [all_vertices(g[0][i], g[2][i], own_right[i], common[0][i]) for i in range(5)]
    row.extend(result[0][5:7])
    row.append(row[0])
    result.append(row)
    return result


def build(s, o, j, group=lambda d: d):
    a, b, c = o
    raw = defaultdict(Form)
    keys = set()

    def add(x, d, y, e, scale, h, g, common):
        block = products(g, common, j, b, d[0], e[0], h)
        if block is None:
            return
        for i, row in enumerate(block):
            left = (x, group(d), i)
            for k, value in enumerate(row):
                right = (y, group(e), k)
                keys.update((left, right))
                if left <= right:
                    raw[left, right].add(value, scale)

    for x in range(2):
        order = (c, b, a) if x else o
        v = s.views[order]
        for d in sorted({p.degree() for p in v.rows(0)}):
            add(x, d, x, d, order[0], d[0], *_diagonal(s, order, d))
        for y in range(x, 2):
            cross = int(x != y)
            source = (a, c, b) if cross else order
            for p in s.views[source].rows(cross):
                d = p.degree()[::-1] if cross else p.degree()
                e = p.degree(1)[::-1] if cross else p.degree(1)
                scale = order[0] * (c if cross else order[0] - 1)
                add(x, d, y, e, scale, *_entries(p))
    labels = sorted(keys)
    return labels, [[raw[min(i, j), max(i, j)] for j in labels] for i in labels]


def apply(s, *, full=False, levels=(1, 2)):
    group = (lambda d: d) if full else (lambda d: d[0])
    for o in sorted(s.views):
        if o[0] > o[2]:
            continue
        for j in levels:
            _, b = build(s, o, j, group)
            if b:
                s.blocks.append(b)
