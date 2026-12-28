"""Gram conditions on neighbors grouped by physical degree class."""

from collections import defaultdict
from unequal import Form, total
from joint_spectral import pair, root, degrees
from joint_quotient import clip


def index(order, side, d, mode):
    x = order[side]
    others = [k for k in order if k != x]
    return (x, clip(mode, d if others[0] < others[1] else d[::-1]))


def order(x, y):
    return (x, y, 3 - x - y) if x != y else (x, *sorted({0, 1, 2} - {x}))


def table(s, mode):
    """Gram of neighborhood sums over each class, including the class itself."""
    shape = s.context_sizes
    gram = defaultdict(Form)

    def enter(i, j, u, fac):
        gram[i, j].add(u, fac)

    for x, a in enumerate(shape):
        for y, b in enumerate(shape):
            dest = int(x != y)
            pi = order(x, y)
            o = tuple(shape[h] for h in pi)
            v = s.views[o]
            mul = a * (b - 1 + dest)
            for p in v.rows(dest):
                i, j = [index(pi, k, p.degree(l), mode) for l, k in enumerate(p.colours)]
                left = [[1]] + [p.neighbours(k) for k in (1, 2)]
                right = []
                for k in range(3):
                    if k == dest:
                        right.append([2])
                    else:
                        ids = [n + 3 for n, (h, t) in enumerate(p.cells) if h == k and t & 2]
                        if p.edges and k == 0:
                            ids.append(1)
                        right.append(ids)
                for k, u in enumerate(left):
                    for h, w in enumerate(right):
                        enter((i, pi[k]), (j, pi[h]), p.inner(u, w), mul)
            if dest:
                continue
            for d in degrees(v):
                i = index(pi, 0, d, mode)
                t = root(s, o, d, "t")
                m = root(s, o, d, "m")
                n = root(s, (a, o[2], o[1]), d[::-1], "m")
                for k, line in enumerate(((t, t, t), (t, m, Form()), (t, Form(), n))):
                    for h, w in enumerate(line):
                        enter((i, pi[k]), (i, pi[h]), w, a)
                    enter(None, (i, pi[k]), line[k], a)
                    enter((i, pi[k]), None, line[k], a)
    gram[None, None] = 10 * s.one
    return gram


def matrix(G, keys):
    return [
        [G[x, y] if i <= j else G[y, x] for j, y in enumerate(keys)] for i, x in enumerate(keys)
    ]


def neighbors(s, x, mode):
    """Scalar Gram of counts and masses of neighbors in each class."""
    shape = s.context_sizes
    G = defaultdict(Form)

    def add(i, j, r, t, w, z, fac):
        for k, l, u in ((0, 0, r), (1, 0, t), (0, 1, w), (1, 1, z)):
            G[(i, k), (j, l)].add(u, fac)

    for y, a in enumerate(shape):
        pi = order(y, x)
        o = tuple(shape[h] for h in pi)
        v = s.views[o]
        for d in degrees(v):
            i = index(pi, 0, d, mode)
            r, t, h = [root(s, o, d, k) for k in ("r", "t", "second")]
            mul = a * (d[0] if x != y else 1)
            add(i, i, r, t, t, h, mul)
        for z, b in enumerate(shape):
            pi = order(y, z)
            o = tuple(shape[h] for h in pi)
            dest = int(y != z)
            for p in s.views[o].rows(dest):
                if x == y == z:
                    continue
                k = int(bool(p.edges)) if x in (y, z) else p.counts[pi.index(x)][2]
                if not k:
                    continue
                i, j = [index(pi, h, p.degree(l), mode) for l, h in enumerate(p.colours)]
                add(
                    i,
                    j,
                    p.r,
                    p.g[1][1],
                    p.g[2][2],
                    pair(s, o, p, "product"),
                    a * (b - 1 + dest) * k,
                )
    return G


def apply(s, mode="full"):
    old = len(s.ids)
    G = table(s, mode)
    keys = sorted({i for i, j in G if i is not None})
    last = {x: max(i for i, j in keys if i[0] == x) for x in range(3)}
    cols = [None] + [(i, x) for i, x in keys if i != last[i[0]]]
    s.blocks.append(matrix(G, cols))
    for x, a in enumerate(s.context_sizes):
        if a in s.context_sizes[:x]:
            continue
        gram = neighbors(s, x, mode)
        keep = sorted({i for i, j in gram if i[1] or i[0][0] == x or i[0] != last[i[0][0]]})
        s.blocks.append(matrix(gram, keep))
    if len(s.ids) != old:
        raise ValueError("Missing prior variables")


def weighted(s, mode="full"):
    """Nonnegative center weights from the cap and the two-tens floor."""
    G = table(s, mode)
    for x, a in enumerate(s.context_sizes):
        if a in s.context_sizes[:x]:
            continue
        H = neighbors(s, x, mode)
        labels = sorted({i for (i, k), j in H})
        last = {y: max(i for i in labels if i[0] == y) for y in range(3)}
        keep = [i for i in labels if i[0] == x or i != last[i[0]]]
        weights = [(10, -9)]
        if a == 10 and s.context_sizes.count(10) >= 2:
            weights.append((-2413, 12000))
        for u, v in weights:
            W = {}
            for i in labels:
                for j in labels:
                    W[i, j] = u * H[(i, 0), (j, 0)] + v * G[(i, x), (j, x)]
                    if i <= j:
                        s.pos.append(W[i, j])
                # Distinct endpoints of the same class. A marked center
                # has coefficient one on its own class and zero on the others.
                if i[0] != x:
                    s.pos.append(W[i, i] - total(W[i, j] for j in labels if j[0] == x))
            s.blocks.append(matrix(W, keep))
    s.dedup()
