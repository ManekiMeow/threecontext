"""Degree-three events missed by four-cycles. See JOINT_TRIPLES_MISSED.md."""

from math import comb

import joint_triples_cycles as cycles
from unequal import total


def slots(s, o):
    """Sum c−2|U| over four-cycles, using one of their two pairs."""
    a, _, c = o
    return comb(a, 2) * total(
        (c - 2 * sum(p.counts[2])) * comb(p.counts[1][2], 2) * p.r for p in s.views[o].rows(0)
    )


def high(s, o):
    """Cap twice the missed-cycle count for events with no degree three."""
    a, b, c = o
    m = max(p.degree()[0] for p in s.views[b, a, c].rows(0))
    return (
        a
        * c
        * total(
            min(m - 1, a - 1 - p.degree()[0]) * comb(p.counts[2][1], 2) * p.g[1][1]
            for p in s.views[c, a, b].rows(1)
            if not p.edges and 3 not in p.degree()
        )
    )


def rows(s):
    for o, d in cycles.rows(s):
        a, b, c = o
        q = b, a, c
        r = 1280 * d - 10 * (slots(s, o) + slots(s, q))
        for t in sorted({o, q}):
            yield t, r + 9 * high(s, t)


def apply(s):
    s.pos.extend(r for o, r in rows(s))
