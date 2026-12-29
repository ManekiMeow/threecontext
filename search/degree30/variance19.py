"""Tighten d19.py using the second moment of the root probability."""

from collections import defaultdict
from model import Form, total
from d19 import cap


def apply(s, *, enhanced=False, cap=cap):
    """Call after d19.apply(s). All extra variables have absolute value <= 1."""
    q, y, w, mass = (defaultdict(Form) for _ in range(4))
    for p in s.rows(1):
        if not p.edges:
            continue
        d, h = p.degree(), p.degree(1)
        name = tuple(sorted((d, h)))
        q[d].add(s.var("d19", "square", name), 10)
        y[d].add(s.var("d19", "half_product", name), 20)
        w[d].add(s.energy[p.counts], 10)
        mass[d].add(p.g[2][2], 10)
    rows = defaultdict(list)
    for p in s.rows(0):
        rows[p.degree()].append(p)
    zero = Form()
    for d, group in sorted(rows.items()):
        e = d[::-1]
        if d > e:
            continue
        a, b = cap(d, enhanced)
        r = total(p.r for p in group)
        t = total(p.g[1][1] for p in group)
        h = 2 * s.var("d19", "half_second", d)
        s.pos.append(a * t - b * h)
        sectors = [(d[0], q[d], w[d], mass[d], y[d])]
        if d != e:
            sectors.append((e[0], q[e], w[e], mass[e], y[e]))
        sectors.append(
            (
                11 - sum(d),
                r - q[d] - q[e],
                t - w[d] - w[e],
                10 * r - mass[d] - mass[e],
                10 * t - y[d] - y[e],
            )
        )
        for k, z, v, m, u in sectors:
            # L = 10k/9 is a cap on this sector's total scaled mass.
            g, j = 10 * k * v - 9 * h, 10 * k * t - 9 * u
            s.pos.append(a * (10 * k * z - 9 * t) - b * g)
            s.blocks.append(
                [
                    [g, j, zero, zero],
                    [j, 10 * k * m, 9 * u, 9 * m],
                    [zero, 9 * u, 9 * h, 9 * t],
                    [zero, 9 * m, 9 * t, 9 * r],
                ]
            )
        s.blocks.append(
            [
                [h, w[d], w[e], t - w[d] - w[e]],
                [w[d], q[d], zero, zero],
                [w[e], zero, q[e], zero],
                [t - w[d] - w[e], zero, zero, r - q[d] - q[e]],
            ]
        )
