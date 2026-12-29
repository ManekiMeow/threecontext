"""Conditional scalar moment constraints on adjacent and nonadjacent pairs."""

from collections import defaultdict
from joint_covariance import moment
from joint_spectral import degrees, reversed_root, root, pair
from unequal import total, Form
from twice import arrow


def split(s, o, d, edge):
    a, b, c = o
    v = s.views[o]
    n = d[0] if edge else b - d[0]
    rev, e = reversed_root(o, d)

    def r(name):
        return root(s, o, d, name)

    def z(name):
        return root(s, rev, e, name)

    t, h, m, y, mm, mn = (r(k) for k in ("t", "second", "m", "y", "mass2", "mass_mix"))
    l, x, ll = (z(k) for k in ("m", "y", "mass2"))
    group = [p for p in v.rows(1, d) if bool(p.edges) == edge]
    jj = b * total(moment(s, o, p, True) for p in group)
    s.eq.extend(
        [
            b * total(moment(s, o, p) for p in group) - n * h,
            b * total(pair(s, o, p, "product") for p in group) - (y if edge else 10 * t - y),
        ]
    )
    if not group:
        return []
    top = [
        [n * h, n * y, n * x, y if edge else 10 * t - y],
        [n * y, n * mm, n * mn, mm if edge else 10 * m - mm],
        [n * x, n * mn, n * ll, mn if edge else 10 * l - mn],
    ]
    top.append([row[3] for row in top] + [jj])
    # Gram of t_i, M_B, M_C, t_j, and partner class indicators.
    columns = defaultdict(lambda: [Form() for _ in range(5)])
    for p in group:
        degree = p.degree(1)
        key = (degree, p.counts[2][2])
        for row, val in zip(
            columns[key],
            (
                p.g[1][1],
                p.inner([0], p.neighbours(1)),
                p.inner([0], p.neighbours(2)),
                p.g[2][2],
                p.r,
            ),
        ):
            row.add(val, b)
    arrow(s, top, columns.values())

    return list(columns)


def apply(s):
    """Call after joint_covariance. Return the labels for exact entry tests."""
    old = len(s.ids)
    output = {}
    for o, v in s.views.items():
        for d in degrees(v):
            for edge in (True, False):
                labels = split(s, o, d, edge)
                if labels:
                    output[o, d, edge] = labels
    if len(s.ids) != old:
        raise ValueError("Requires joint covariance")
    return output
