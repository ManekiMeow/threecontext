"""Reverse-degree rectangles for unequal contexts. See JOINT_RECTANGLES.md."""

from collections import defaultdict

from unequal import Form


def _orders(s):
    # i in A and z in B. w in B or C, z,w distinct and both adjacent to i.
    for o in s.views:
        yield o, 0
        yield o, 1


def _labels(cross):
    # j in A other than i, or in C if both z,w are in B.
    return [(other, mask) for other in range(2 - cross) for mask in (1, 2, 3)]


def _weight(which, r, i, z, w):
    if which == "count":
        return r
    return 10 * r - 9 * {"i": i, "z": z, "w": w}[which]


def _first(s, o, cross, which):
    """Sum over i,z first, retaining both degrees of each.

    When weighting w use i,w instead, so the second key names w's degrees.
    """
    a, b, c = o
    swapped = which == "w"
    v = s.views[a, c, b] if swapped and cross else s.views[o]
    out = {}
    for p in v.rows(1):
        if not p.edges:
            continue
        d = p.degree()[::-1] if swapped and cross else p.degree()
        times = d[0 if swapped else cross] - int(not cross)
        if times:
            weight = _weight(which, p.r, p.g[1][1], p.g[2][2], p.g[2][2])
            out[d, p.degree(1)] = (a * v.context_sizes[1] * times) * weight
    return out


def _direct(s, o, cross, which):
    """Sum over i,j first. Count choices of z,w with the specified adjacencies to j."""
    a, b, c = o
    out = defaultdict(Form)
    for other, mask in _labels(cross):
        v = s.views[a, c, b] if other else s.views[o]
        x, y = 1 + other, 1 + other + cross
        fac = a * (c if other else a - 1)
        u, t = (3 if mask & 1 else 1), (3 if mask & 2 else 1)
        hit = int(x == y and u == t)
        for p in v.rows(other):
            m, n = p.counts[x][u - 1], p.counts[y][t - 1]
            if not m or n <= hit:
                continue
            d = p.degree()[::-1] if other else p.degree()
            z, w = p.cell(x, u), p.cell(y, t)
            g = p.g
            f = m * (n - hit)
            weight = _weight(which, f * p.r, f * g[1][1], (n - hit) * g[z][z], (m - hit) * g[w][w])
            out[d, (other, mask)].add(weight, fac)
    return out


def _reverse(s, o, cross, which):
    """Sum over z,w first. Each i is in their common A cell."""
    a, b, c = o
    v = s.views[b, c, a] if cross else s.views[b, a, c]
    side = 1 + cross
    for p in v.rows(cross):
        n = p.counts[side][2]
        if not n:
            continue
        i = p.cell(side, 3)
        g = p.g
        weight = _weight(which, n * p.r, g[i][i], n * g[1][1], n * g[2][2])
        counts = {
            (other, mask): p.counts[side + other][mask - 1] - int((other, mask) == (0, 3))
            for other, mask in _labels(cross)
        }
        yield p, weight, counts


def _panel(s, o, cross, which):
    """Gram of the degree indicators together with the terminal multiplicities."""
    _, b, c = o
    fac = b * (c if cross else b - 1)
    first = _first(s, o, cross, which)
    labels = _labels(cross)
    ids = {x: j for j, x in enumerate(sorted({d for d, h in first}))}
    n = len(ids)
    m = n + len(labels)
    block = [[Form() for _ in range(m)] for _ in range(m)]
    for (d, _), v in first.items():
        block[ids[d]][ids[d]].add(v)
    for (d, name), v in _direct(s, o, cross, which).items():
        block[ids[d]][n + labels.index(name)].add(v)
    for _, v, counts in _reverse(s, o, cross, which):
        for j, x in enumerate(labels):
            for k in range(j, len(labels)):
                f = counts[x] * counts[labels[k]]
                if f:
                    block[n + j][n + k].add(v, fac * f)
    for i in range(m):
        for j in range(i):
            block[i][j] = block[j][i]
    s.blocks.append(block)


def apply(s, mode="deficit"):
    """Zero new variables. 'tip' uses only the z-deficit and both orderings."""
    if mode not in ("counts", "deficit", "tip"):
        raise ValueError(mode)
    for o, cross in _orders(s):
        if mode == "tip":
            _panel(s, o, cross, "z")
            continue
        # The opposite order is redundant once both endpoint weights are included.
        if cross and o[1] > o[2]:
            continue
        _panel(s, o, cross, "count")
        if mode == "deficit":
            _panel(s, o, cross, "i")
            _panel(s, o, cross, "z")
            if cross and o[1] < o[2]:
                _panel(s, o, cross, "w")


def _split(s, o, cross, which, bucket, scheme):
    a, b, c = o
    fac = b * (c if cross else b - 1)
    first = _first(s, o, cross, which)
    left = defaultdict(Form)
    right = defaultdict(Form)
    for (d, h), v in first.items():
        left[bucket(d), h].add(v)
    for (d, name), v in _direct(s, o, cross, which).items():
        right[bucket(d), name].add(v)
    for p, v, counts in _reverse(s, o, cross, which):
        h = p.degree()[::-1] if cross else p.degree()
        tags = sorted({bucket(d) for d, e in first if e == h})
        if not tags:
            s.eq.append(v)
            continue
        remaining = Form(v)
        for k in tags:
            if k == tags[-1]:
                part = remaining
            else:
                # The free coordinate is normalized by |A| to stay in [0,10].
                part = a * s.var("rect", scheme, which, o, cross, p.counts, k)
                remaining.add(part, -1)
            if len(tags) > 1:
                s.pos.append(part)
            left[k, h].add(part, -fac)
            for name, count in counts.items():
                if count:
                    right[k, name].add(part, -fac * count)
    for rows in (left, right):
        s.eq.extend(r for r in rows.values() if any(r.values()))


def split(s, cuts=(4,), *, both=False, weights=("z",)):
    """Linear reverse-degree split. Use cuts=None to retain every degree."""
    cuts = tuple(cuts) if cuts is not None else None
    weights = tuple(weights)
    if not set(weights) <= {"i", "z", "count"}:
        raise ValueError(weights)

    def label(k):
        return k if cuts is None else sum(k >= t for t in cuts)

    for o, cross in _orders(s):

        def bucket(d, cross=cross):
            return tuple(map(label, d)) if both else label(d[cross])

        for which in weights:
            _split(s, o, cross, which, bucket, (cuts, both))
