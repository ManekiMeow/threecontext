"""Common witnesses coupled to both endpoints of a missing pair. See JOINT_ENDPOINT.md."""

from unequal import Form, total


def marks(p):
    projected = p.proj(0, 2)
    return (
        p.r,
        p.g[1][1],
        p.inner([0], p.neighbours(1)),
        p.inner([0], p.neighbours(2)),
        p.inner(projected, projected),
    )


def balances(s):
    """Multiply each root statistic by the directed degree or sum it over contacts."""
    for order, view in sorted(s.views.items()):
        _, b, _ = order
        for d in sorted({p.degree() for p in view.rows(0)}):
            own = [marks(p) for p in view.rows(0, d)]
            cross = [marks(p) for p in view.rows(1, d) if p.edges]
            for j, tag in enumerate(
                ("count", "root mass", "first list", "second list", "projection")
            ):
                yield (
                    (order, d, tag),
                    d[0] * total(x[j] for x in own) - b * total(y[j] for y in cross),
                )


def neighbors(p, side, k):
    mask = 1 << k
    return [h for h, (i, t) in enumerate(p.cells, 3) if i == side and t & mask]


def build(s, o, group=lambda d: d):
    """Return labels and Gram entries in order (source A, endpoints B and C)."""
    a, b, c = o
    keys = set()
    raw = {}

    def add(left, right, value, coef):
        keys.update([left, right])
        if left <= right:
            raw.setdefault((left, right), Form()).add(value, coef)

    # Endpoint tags, one set per missing pair.
    for p in s.views[b, c, a].rows(1):
        if p.edges:
            continue
        first = group(p.degree()[::-1])
        second = group(p.degree(1)[::-1])
        cols = {
            (1, first, 0): 0,
            (1, first, 1): 1,
            (2, second, 0): 0,
            (2, second, 1): 2,
        }
        for left, i in cols.items():
            for right, j in cols.items():
                add(left, right, p.g[i][j], b * c)

    # Pair an endpoint tag with a witness, summing over the other endpoint.
    for side, target, last in [(1, b, c), (2, c, b)]:
        for p in s.views[a, target, last].rows(1):
            if not p.edges:
                continue
            u, v = p.degree()
            d = group((u, v) if side == 1 else (v, u))
            tag = group(p.degree(1))
            for j, h in enumerate((0, 2)):
                g = p.g[h]
                opposite = p.inner([h], p.neighbours(2))
                vals = [
                    v * g[0],
                    v * g[1],
                    v * p.inner([h], p.neighbours(1)),
                    v * opposite,
                    v * g[1],
                    v * g[1] if j == 0 else Form(),
                    v * g[2],
                    opposite,
                    v * p.g[1][2],
                    g[1] if j == 0 else Form(),
                ]
                if side == 2:
                    vals = vals[:2] + [vals[i ^ 1] for i in range(2, 10)]
                for k, entry in enumerate(vals):
                    add((side, tag, j), (3, d, k), entry, a * target)

    # Witness products. For x=y the second mark is a dummy, averaged out.
    for p in s.views[o].rows(0):
        for same in (True, False):
            i, j = p.degree() if same else (p.counts[1][2], p.counts[2][2])
            if not i or not j:
                continue

            def slots(h, p=p, same=same):
                nb = neighbors(p, 1, h)
                nc = neighbors(p, 2, h)
                pb = p.proj(h, 1)
                pc = p.proj(h, 2)
                v = [[0], [1 + h], nb, nc, pb, pc]
                if same:
                    return v + [nb, nc, pb, pc]
                return v + [
                    [p.cell(1, 3)],
                    [p.cell(2, 3)],
                    [p.projections[h, 1, 3]],
                    [p.projections[h, 2, 3]],
                ]

            other = int(not same)
            first = group(p.degree())
            second = group(p.degree(other))
            left = slots(0)
            right = slots(other)
            for k, L in enumerate(left):
                for h, R in enumerate(right):
                    if (first, k) > (second, h):
                        continue
                    # A dependent slot has already summed over the indicated endpoint.
                    mul = (1 if k in (6, 8) or h in (6, 8) else i) * (
                        1 if k in (7, 9) or h in (7, 9) else j
                    )
                    add(
                        (3, first, k),
                        (3, second, h),
                        p.inner(L, R),
                        mul * (a if same else a * (a - 1)),
                    )
    labels = sorted(keys)
    return labels, [
        [raw.get((min(i, j), max(i, j)), Form()) for j in labels] for i in labels
    ]


def apply(s, *, full=False):
    """Include both orientations in the scalar equalities. Use one order for each Gram."""
    s.eq.extend(row for _, row in balances(s))
    for o in sorted(s.views):
        if o[1] <= o[2]:
            group = (lambda d: d) if full else (lambda d: (d[0] == 2, d[1] == 2))
            _, matrix = build(s, o, group)
            if matrix:
                s.blocks.append(matrix)
