"""Charge deficits only outside both C lists. See JOINT_TRIPLES_OUTSIDE.md."""

from math import comb

from joint_triples import chosen, score
from unequal import Form, total


def rows(s):
    for o, v in sorted(s.views.items()):
        a, b, c = o
        if c != 10:
            continue
        for restrict in False, True:
            out = Form()
            for p in v.rows(0):
                m = p.counts[1][2]
                if not m:
                    continue
                r = score(p.degree(), p.degree(1), p.counts[2][2], restrict)
                if r:
                    mass = total(p.g[j][j] for j, (side, _) in enumerate(p.cells, 3) if side == 2)
                    outside = 10 * (1 - sum(p.counts[2])) * p.r + 9 * mass
                    out.add(outside, comb(a, 2) * m * r)
            for p in v.rows(1):
                d, k = p.degree(1)
                if p.edges and (d == 2 or k < 3) and chosen(p.degree(), restrict):
                    out.add(p.r, 10 * a * b * (d - 1))
            yield o, restrict, out


def apply(s):
    s.pos.extend(row for _, _, row in rows(s))
