"""Gram of the terminal class sums after removing each endpoint direction."""

from collections import defaultdict

from joint_spectral import root
from unequal import Form


def _diagonal(s, o, d):
    a, b, c = o
    r, t, m, w = [root(s, o, d, k) for k in ("r", "t", "m", "w")]
    n = root(s, (a, c, b), d[::-1], "m")
    z = Form()
    g = [[10 * r, t, m, n, t], [t, t, t, t, w], [m, t, m, z, t], [n, t, z, n, z], [t, w, t, z, w]]
    common = [[m, t, m, z, t], [t, w, t, z, w], [m, t, m, z, t], [z] * 5, [t, w, t, z, w]]
    return g, common


def _entries(p):
    cross = p.colours[1]
    target = 1 + cross

    def columns(i):
        def neighbors(k):
            return [
                3 + j for j, (side, mask) in enumerate(p.cells) if side == k and mask & (1 << i)
            ]

        other = neighbors(1 - i if cross else 2)
        if cross and p.edges:
            other.append(2 - i)
        return [[0], [1 + i], neighbors(target), other, p.proj(i, target)]

    g = [[p.inner(x, y) for y in columns(1)] for x in columns(0)]
    n = p.counts[target][2]
    if not n:
        return n, g, None

    def projected(i):
        j = p.cell(target, 3)
        k = p.projections[i, target, 3]
        return (j, k, j, None, k)

    common = [
        [Form() if i is None or j is None else p.g[i][j] for j in projected(1)]
        for i in projected(0)
    ]
    return n, g, common


def matrix(s, o, mode):
    """For each z in B sum (I-P_z) times the five columns over i adjacent to z."""
    a, b, c = o
    table = defaultdict(Form)

    def label(side, d):
        if mode == "context":
            return (side,)
        if mode == "degree":
            return side, d[0]
        if mode == "full":
            return side, *d
        raise ValueError(mode)

    def add(x, d, y, e, n, g, common, scale):
        # The projection of each column on the root's B list, in column coordinates.
        target = (2, 4, 2, None, 4)
        left, right = label(x, d), label(y, e)
        for i, u in enumerate(target):
            for j, v in enumerate(target):
                row = table[(left, i), (right, j)]
                row.add(g[i][j], scale * (b * n - d[0] * e[0]))
                if n:
                    row.add(common[i][j], -b * scale)
                if v is not None:
                    row.add(g[i][v], d[0] * scale)
                if u is not None:
                    row.add(g[u][j], e[0] * scale)
                if u is not None and v is not None:
                    row.add(g[u][v], -scale)

    for x in range(2):
        order = (c, b, a) if x else o
        v = s.views[order]
        for d in sorted({p.degree() for p in v.rows(0)}):
            add(x, d, x, d, d[0], *_diagonal(s, order, d), order[0])
        for y in range(x, 2):
            cross = int(x != y)
            source = s.views[a, c, b] if cross else v
            scale = order[0] * (c if cross else order[0] - 1)
            for p in source.rows(cross):
                d = p.degree()[::-1] if cross else p.degree()
                e = p.degree(1)[::-1] if cross else p.degree(1)
                add(x, d, y, e, *_entries(p), scale)
    labels = sorted({key for pair in table for key in pair})
    return labels, [[table[min(i, j), max(i, j)] for j in labels] for i in labels]


def apply(s, mode="context"):
    """Use after joint.extend. Modes context, degree and full cost zero coordinates."""
    old = len(s.ids)
    for o in s.views:
        if o[0] <= o[2]:
            _, block = matrix(s, o, mode)
            s.blocks.append(block)
    if len(s.ids) != old:
        raise ValueError("Missing spectral coordinates. Use after joint.extend.")
