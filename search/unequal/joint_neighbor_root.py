"""Neighbor counts and population counts in the rooted moment tests."""

from collections import defaultdict

from joint_neighbor_frame import Data
from joint_neighbors import index, neighbors, order
from joint_quotient import clip
from joint_spectral import degrees, reversed_root, root
from unequal import Form, total


def state_counts(s, t):
    """Append count multiples of the state to all the neighborhood columns."""
    rows = [(i, x) for x in range(3) for i in t.keep]
    if not rows:
        return
    cols = [None] + t.keep
    block = []
    for k, i in enumerate(rows):
        block.append(
            [block[l][k] if l < k else 10 * t.G[i, j] for l, j in enumerate(rows)]
            + [10 * t.mn[i, j] for j in cols]
        )
    for k, i in enumerate(cols, len(rows)):
        block.append(
            [block[l][k] for l in range(k)]
            + [100 * t.nn[i, j] for j in cols[k - len(rows) :]]
        )
    s.blocks.append(block)


def edge_marks(s, x):
    """Sum 1,t_i and both neighborhood masses on incident class pairs."""
    shape = s.context_sizes
    a = shape[x]
    out = defaultdict(lambda: [Form() for _ in range(4)])
    for y, b in enumerate(shape):
        if y == x:
            continue
        pi = order(x, y)
        o = tuple(shape[h] for h in pi)
        for p in s.views[o].rows(1):
            if not p.edges:
                continue
            i, j = (index(pi, k, p.degree(k), "full") for k in (0, 1))
            data = [p.r, p.g[1][1]] + [
                p.inner([0], p.neighbours(pi.index(h))) for h in range(3) if h != x
            ]
            for f, m in zip(out[i, j], data, strict=True):
                f.add(m, a * b)
    return out


def balance(s, x, marks):
    """Retain the far endpoint's mass when reindexing length-two paths."""
    H = neighbors(s, x, "full")
    labels = sorted({i for (i, k), j in H})
    for j in labels:
        if j[0] == x:
            continue
        for k, y in enumerate(sorted({0, 1, 2} - {x}), 2):
            s.eq.append(
                total(row[k] for (u, v), row in marks.items() if v == j)
                - total(H[(i, 1), (j, 0)] for i in labels if i[0] == y)
            )


def rooted(s, t, x, mode, threshold, equations):
    def compress(i):
        z, d = i
        h = clip(mode, d)
        if threshold is not None:
            h = tuple(int(k >= threshold) for k in h)
        return z, h

    a = t.shape[x]
    pi = order(x, x)
    o = tuple(t.shape[h] for h in pi)
    gram = defaultdict(Form)
    for d in degrees(s.views[o]):
        i = compress((x, d))
        r, u, h, m, y, mm, mn = (
            root(s, o, d, name)
            for name in ("r", "t", "second", "m", "y", "mass2", "mass_mix")
        )
        l, z, ll = (root(s, *reversed_root(o, d), name) for name in ("m", "y", "mass2"))
        vals = [[r, u, m, l], [u, h, y, z], [m, y, mm, mn], [l, z, mn, ll]]
        for k, row in enumerate(vals):
            for j, q in enumerate(row):
                gram[i, k, j].add(q, a)

    marks = edge_marks(s, x)
    if equations:
        balance(s, x, marks)
    edges = defaultdict(Form)
    for (i, j), row in marks.items():
        for k, w in enumerate(row):
            edges[compress(i), k, compress(j)].add(w)

    main = [(i, k) for i in t.labels if i[0] == x for k in range(4)]
    counts = t.keep
    other = [j for j in counts if j[0] != x]
    block = []
    for i, k in main:
        block.append(
            [gram[i, k, l] if i == j else Form() for j, l in main]
            + [t.nn[i, j] if not k else t.mn[(i, pi[k - 1]), j] for j in counts]
            + [edges[i, k, j] for j in other]
        )
    for k, i in enumerate(counts, len(main)):
        block.append(
            [block[l][k] for l in range(k)]
            + [a * t.nn[i, j] for j in counts[k - len(main) :]]
            + [t.qn[(j, x), i] for j in other]
        )
    start = len(block)
    for k, i in enumerate(other, start):
        block.append(
            [block[l][k] for l in range(k)]
            + [t.B[(i, x), (j, x)] for j in other[k - start :]]
        )
    s.blocks.append(block)


def apply(s, mode="full", *, threshold=None, equations=True, augment=True):
    """No earlier calls to the neighborhood routines are needed."""
    old = len(s.ids)
    t = Data(s, mode, threshold, False)
    for x, a in enumerate(t.shape):
        if a not in t.shape[:x]:
            rooted(s, t, x, mode, threshold, equations)
    if augment:
        state_counts(s, t)
    if len(s.ids) != old:
        raise ValueError("Missing prior variables")
