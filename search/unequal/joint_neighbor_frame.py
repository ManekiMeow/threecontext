"""Frame tests for neighborhood sums using class counts and deficit bounds.

All products come from the joint model. See JOINT_NEIGHBOR_FRAME.md.
"""

from collections import defaultdict

from joint_neighbors import index, matrix, neighbors, order, table
from joint_population import rows
from joint_quotient import clip
from joint_spectral import bounds, degrees, reversed_root, root
from unequal import Form, total


def degree(i, x):
    y, d = i
    return 1 if x == y else d[sorted({0, 1, 2} - {y}).index(x)]


def mass_count(s):
    """m[(i,x),j] is the state coefficient of the x-sum times n_j."""
    shape = s.context_sizes
    m = defaultdict(Form)
    for y, a in enumerate(shape):
        for z, b in enumerate(shape):
            dest = int(y != z)
            pi = order(y, z)
            o = tuple(shape[h] for h in pi)
            view = s.views[o]
            mul = a * (b - 1 + dest)
            for p in view.rows(dest):
                i, j = (
                    index(pi, k, p.degree(l), "full") for l, k in enumerate(p.colours)
                )
                m[(i, y), j].add(p.g[1][1], mul)
                for k in (1, 2):
                    m[(i, pi[k]), j].add(p.inner([0], p.neighbours(k)), mul)
            if dest:
                continue
            for d in degrees(view):
                i = index(pi, 0, d, "full")
                m[(i, y), i].add(root(s, o, d, "t"), a)
                for k, u in ((1, (o, d)), (2, reversed_root(o, d))):
                    m[(i, pi[k]), i].add(root(s, *u, "m"), a)
    return m


def balance(s, m, labels):
    """Sum incidence by opposite endpoints, retaining each population count."""
    shape = s.context_sizes
    seen = set()
    for x, a in enumerate(shape):
        for y, b in enumerate(shape):
            if x == y or (a, b) in seen:
                continue
            seen.add((a, b))
            for j in labels:
                s.eq.append(
                    total(m[(i, x), j] for i in labels if i[0] == y)
                    - total(degree(i, y) * m[(i, x), j] for i in labels if i[0] == x)
                )


class Data:
    def __init__(self, s, mode, threshold, equations):
        def compress(i):
            y, d = i
            h = clip(mode, d)
            if threshold is not None:
                h = tuple(int(k >= threshold) for k in h)
            return y, h

        self.shape = s.context_sizes
        gram, centre = rows(s, "full")
        raw = sorted({u for u, v in centre})
        self.labels = sorted({compress(i) for i in raw})
        self.last = {y: max(i for i in self.labels if i[0] == y) for y in range(3)}
        self.keep = [i for i in self.labels if i != self.last[i[0]]]
        m = mass_count(s)
        if equations:
            balance(s, m, raw)
        # Products of n, q and m. Here q_i is the total neighbor count
        # of a class, and m_i the corresponding sum weighted by t.
        self.nn, self.qn, self.mn, self.qq, self.mq = (
            defaultdict(Form) for _ in range(5)
        )
        self.nn[None, None] = s.one
        for u in raw:
            i = compress(u)
            v = gram[None, (u, 0)]
            self.nn[None, i].add(v)
            self.nn[i, None].add(v)
            for x in range(3):
                self.qn[(i, x), None].add(v, degree(u, x))
            for w in raw:
                j = compress(w)
                b = gram[(u, 0), (w, 0)]
                self.nn[i, j].add(b)
                for x in range(3):
                    r = m[(u, x), w]
                    self.qn[(i, x), j].add(b, degree(u, x))
                    self.mn[(i, x), j].add(r)
                    for z in range(3):
                        self.qq[(i, x), (j, z)].add(b, degree(u, x) * degree(w, z))
                        self.mq[(i, x), (j, z)].add(r, degree(w, z))

        def collapse(v):
            return None if v is None else (compress(v[0]), v[1])

        self.G = defaultdict(Form)
        for (u, v), form in table(s, "full").items():
            self.G[collapse(u), collapse(v)].add(form)
        for i in self.labels:
            for x in range(3):
                self.mn[(i, x), None] = self.G[(i, x), None]

        # B is the unweighted count product within one target.
        self.B = defaultdict(Form)
        for x in range(3):
            for ((i, k), (j, l)), form in neighbors(s, x, "full").items():
                if not k and not l:
                    self.B[(compress(i), x), (compress(j), x)].add(form)


def weighted(s, t):
    """Include class counts constant over the centers in each weighted test."""
    for x, a in enumerate(t.shape):
        if a in t.shape[:x]:
            continue
        rows = [(i, x) for i in t.labels if i[0] == x or i in t.keep]
        cols = t.keep
        weights = [(10, -9)]
        if a == 10 and t.shape.count(10) >= 2:
            weights.append((-2413, 12000))
        for u, v in weights:
            g = {}
            for i in rows:
                for j in rows:
                    g[i, j] = u * t.B[i, j] + v * t.G[i, j]
                for j in cols:
                    g[i, j] = u * t.qn[i, j] + v * t.mn[i, j]
            for i in cols:
                for j in cols:
                    g[i, j] = (a * u + 10 * v) * t.nn[i, j]
            s.blocks.append(matrix(g, rows + cols))


def frame_block(t, H, lift):
    # Choose the integer r nearest 90/a so 9Y - r q psi has small state part.
    r = [(180 + a) // (2 * a) for a in t.shape]
    cols = [(i, x) for x in range(3) for i in t.keep]
    extra = [(j, x) for x in range(2) for j in [None] + t.keep] if lift else []
    if not cols:
        return []

    def entry(i, j):
        x, y = i[1], j[1]
        q = t.qq[i, j]
        g = (
            810 * t.G[i, j]
            - 9 * r[y] * t.mq[i, j]
            - 9 * r[x] * t.mq[j, i]
            + r[x] * r[y] * q
        )
        if x != y:
            return -20 * g
        delta = 10 * t.B[i, j] - 9 * t.G[i, j]
        bound = 10 * (t.shape[x] - 9) * delta - (10 - r[x]) * (
            (10 + r[x]) * q - 9 * t.mq[i, j] - 9 * t.mq[j, i]
        )
        return (H - 20) * g + (60 - H) * bound

    def mixed(i, j):
        x, y = i[1], j[1]
        return (400 if x == y else -200) * (9 * t.mn[i, j[0]] - r[x] * t.qn[i, j[0]])

    def gram(i, j):
        return (4000 if i[1] == j[1] else -2000) * t.nn[i[0], j[0]]

    block = []
    for u, i in enumerate(cols):
        block.append(
            [block[v][u] if v < u else entry(i, j) for v, j in enumerate(cols)]
            + [mixed(i, j) for j in extra]
        )
    for u, i in enumerate(extra, len(cols)):
        block.append(
            [block[v][u] for v in range(u)]
            + [gram(i, j) for j in extra[u - len(cols) :]]
        )
    return block


def apply(s, mode="full", *, threshold=None, lift=False, weights=True, equations=True):
    """Optional cuts with the same coordinates as the joint system."""
    old = len(s.ids)
    t = Data(s, mode, threshold, equations)
    if weights:
        weighted(s, t)
    H, _ = bounds(t.shape)
    block = frame_block(t, H, lift)
    if block:
        s.blocks.append(block)
    if len(s.ids) != old:
        raise ValueError("Missing prior variables")
