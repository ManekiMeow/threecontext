"""Endpoint balances and probability-weighted transfers through a common event."""

from collections import defaultdict
from math import lcm

from joint_density import key
from joint_swapped import path_key
from unequal import Form


def rows(s, o):
    """For paths y-i-z with y in B and z in C, retain T and q at i in A."""
    a, b, c = o
    fields = defaultdict(lambda: [Form() for _ in range(4)])
    for p in s.views[b, c, a].rows(1):
        m = p.counts[2][2]
        if not m:
            continue
        label = path_key(p.degree(), p.degree(1), m, b == c)
        r, t, x, w = fields[label]
        j = p.cell(2, 3)
        r.add(p.r, m)
        t.add(p.g[j][j])
        x.add(p.g[1][j] + p.g[2][j])
        proj = [p.projections[k, 2, 3] for k in (0, 1)]
        w.add(p.inner(proj, proj))
    for label, (r, t, x, w) in sorted(fields.items()):
        f, g, h = [2 * a * s.var("path_cov", o, label, i) for i in range(3)]
        yield label, (r, t, x, w, f, g, h)


def balances(s, o):
    """Sum the middle-event second moment first at an endpoint, then at an edge."""
    a, b, c = o
    table = list(rows(s, o))
    for side, (n, k) in enumerate(((b, c), (c, b))):
        if side and b == c:
            break
        left, right = defaultdict(Form), defaultdict(Form)
        for (u, v, m), fields in table:
            for d in (u, v) if b == c else ((u, v)[side],):
                left[d].add(fields[-1], b * c)
        for p in s.views[a, n, k].rows(1):
            if not p.edges:
                continue
            d, e = p.degree(), p.degree(1)
            label = tuple(min(4, i) for i in e[::-1])
            h = s.var("wedge_second", (a, n, k), d, e)
            right[label].add(h, a * n * d[1] * (1 + int(b == c)))
        for d in sorted(left.keys() | right.keys()):
            yield (side, d), left[d], right[d]


def blocks(fields, floor=False):
    """The Gram of sqrt(T) and q/sqrt(T), weighted by its two probability slacks."""
    _, t, x, w, f, g, h = fields
    for m, n in [(10, -9)] + ([(-2431, 9000)] if floor else []):
        u = m * x + n * g
        yield [[m * t + n * h, u], [u, m * w + n * f]]


def scatter(s, o):
    """Residual after subtracting the mean transfer over the opposite endpoints."""
    a, b, c = o
    fields = list(rows(s, o))
    for side, (n, k) in enumerate(((b, c), (c, b))):
        if side and b == c:
            break
        v, rev = s.views[a, n, k], s.views[n, a, k]
        edges = [p for p in v.rows(1) if p.edges]
        scale = lcm(*(p.degree()[1] for p in edges))
        mult = 1 + int(b == c)
        unweighted, weighted = defaultdict(Form), defaultdict(Form)
        for (u, w, m), values in fields:
            for d in (u, w) if b == c else ((u, w)[side],):
                unweighted[d].add(values[3], b * c * scale)
                weighted[d].add(values[4], b * c * scale)
        for p in edges:
            d, e = p.degree(), p.degree(1)
            label = tuple(min(4, i) for i in e[::-1])
            T = p.g[1][1]
            T2 = s.var("wedge_second", (a, n, k), d, e)
            q2 = s.var("path_edge", key(v, p))
            energy = rev.energy[p.renamed(True, False).counts]
            unweighted[label].add(d[1] * energy + 2 * p.g[1][2], -a * n * scale * mult)
            unweighted[label].add(T, -a * n * mult * (scale // d[1]))
            weighted[label].add(q2, -a * n * scale * mult * d[1])
            weighted[label].add(T2, -a * n * mult * (scale // d[1]))
        for e in sorted({p.degree(1) for p in edges}):
            label = tuple(min(4, i) for i in e[::-1])
            weighted[label].add(s.var("rect_mix", (n, a, k), e), -2 * n * scale * mult)
        for d in sorted(unweighted):
            x, y = unweighted[d], weighted[d]
            yield (side, d, 0), scale, 10 * x - 9 * y
            if s.context_sizes == (10, 10, 11) and a == 10:
                yield (side, d, 1), scale, 9000 * y - 2431 * x


def slopes(s, o):
    """Use the degree beyond a selected edge to weight both its scalar moments."""
    a, b, c = o
    fields = list(rows(s, o))
    for side, (n, k) in enumerate(((b, c), (c, b))):
        if side and b == c:
            break
        v = s.views[a, n, k]
        mult = 1 + int(b == c)
        mixed = defaultdict(Form)
        edges = defaultdict(list)
        for (u, w, m), values in fields:
            for d in (u, w) if b == c else ((u, w)[side],):
                mixed[d].add(values[5], b * c)
        for p in v.rows(1):
            if p.edges:
                d, e = p.degree(), p.degree(1)
                label = tuple(min(4, i) for i in e[::-1])
                h = s.var("wedge_second", (a, n, k), d, e)
                mixed[label].add(h, -a * n * mult)
                edges[label].append((p, h))
        for label in sorted(edges):
            members = edges[label]
            degrees = [p.degree()[1] for p, _ in members]
            tags = {p.degree(1) for p, _ in members}
            for cut in sorted({min(degrees), max(degrees)}):
                signed = 1 if cut == min(degrees) else -1
                y = signed * mixed[label]
                for e in sorted(tags):
                    y.add(s.var("rect_mix", (n, a, k), e), -signed * cut * n * mult)
                r, t, x, h, z = [Form() for _ in range(5)]
                for p, second in members:
                    factor = abs(p.degree()[1] - cut) * a * n * mult
                    r.add(p.r, factor)
                    t.add(p.g[1][1], factor)
                    x.add(p.g[1][2], factor)
                    h.add(second, factor)
                    z.add(s.var("path_edge", key(v, p)), factor)
                yield (side, label, cut), [[r, t, x], [t, h, y], [x, y, z]]


def apply(s):
    old = len(s.ids)
    for o in sorted(s.views):
        a, b, c = o
        if b > c:
            continue
        s.eq.extend(left - right for _, left, right in balances(s, o))
        s.pos.extend(row for _, _, row in scatter(s, o))
        s.blocks.extend(b for _, b in slopes(s, o))
        floor = s.context_sizes == (10, 10, 11) and a == 10
        for _, fields in rows(s, o):
            s.blocks.extend(blocks(fields, floor))
    if len(s.ids) != old:
        raise ValueError("the path and wedge moments must already exist")
