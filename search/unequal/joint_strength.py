"""Additional positive probability and projection identities after the joint model."""

from collections import defaultdict
from unequal import Form
from joint_spectral import population_projections, root, pair
from joint_density import cap
from joint_swapped import clip, swap_key
from joint_refine import label, marks
from twice import arrow


def floors(s):
    """Use the weighted sign bound only where two positive tens are present."""
    if s.context_sizes.count(10) < 2:
        return
    q = s.spectral_traces[0]
    s.pos.append(36 * q - 649 * s.one)
    for o, v in s.views.items():
        a, b, c = o
        for dest in (0, 1):
            for p in v.rows(dest):
                if a == 10:
                    t, r = p.g[1][1], p.r
                    s.pos.append(12000 * t - 2413 * r)
                    y = pair(s, o, p, "product")
                    w = p.g[2][2]
                    n, m = cap(s.views[b, a, c] if dest else v, p.degree(1))
                    s.pos.append(12000 * y - 2413 * w)
                    s.pos.append(12000 * (n * t - m * y) - 2413 * (n * r - m * w))
                    if not dest and all(z[:2] == (1, 1) for z in p.counts[1:]):
                        s.pos.append(37 * r - 20 * (t + w))
                for j, (side, mask) in enumerate(p.cells, 3):
                    if o[side] == 10:
                        s.pos.append(12000 * p.g[j][j] - 2413 * p.counts[side][mask - 1] * p.r)
        if a == 10:
            for d in sorted({p.degree() for p in v.rows(0)}):
                n, m = cap(v, d)
                r, t, h = (root(s, o, d, name) for name in ("r", "t", "second"))
                s.pos.append(12000 * (n * t - m * h) - 2413 * (n * r - m * t))


def projected(s, mode="full"):
    """Strengthen refined columns by projecting the leading vectors to A."""
    for o, v in s.views.items():
        a, b, c = o
        lhs = defaultdict(Form)
        for d in sorted({p.degree() for p in v.rows(0)}):
            _, A, _ = s.incidence_parts[o, d]
            for j in (1, 2):
                lhs[clip(d), j].add(A[1][j] - A[0][0])
            if (o, d) > ((a, c, b), d[::-1]):
                continue
            columns = defaultdict(lambda: [Form() for _ in range(10)])
            for p in v.rows(0, d):
                values = columns[label(p, 0, mode)]
                for row, term in zip(values, marks(p, 0), strict=True):
                    row.add(term, 10 * (a - 1))
            arrow(s, A, columns.values())
        for data in sorted({swap_key(p, 0) for p in v.rows(0)}):
            h, counts, d = data
            if counts[0]:
                lhs[d, 1].add(s.var("swap", o, 0, data, "norm"), -10 * (a - 1))
            if all(counts):
                flipped = ((a, c, b), (h[::-1], counts[::-1], d[::-1]))
                order, k = min((o, data), flipped)
                lhs[d, 2].add(s.var("swap", order, 0, k, "mix"), -10 * (a - 1))
        s.eq.extend(lhs.values())


def apply(s, mode="full"):
    old = len(s.ids)
    floors(s)
    projected(s, mode)
    population_projections(s, mode)
    if old != len(s.ids):
        raise ValueError("Missing prior variables")
    s.dedup()
