"""How often heavy overlaps can coincide in the two opposite contexts.

No new variables. See JOINT_CORRELATION.md.
"""

from math import comb

from unequal import total


def weight(p):
    """Four times the cost of a B pair, in physical order B,A,C."""
    d, e = p.degree()[1], p.degree(1)[1]
    return max(0, 4 + d + e - 4 * p.counts[2][2])


def triples(p, twotens):
    """Maximum marked partners for the A,C pair with common list in B."""
    h = p.counts[2][2]
    # At h=3, a common triple has at most two other A rows, or one
    # when A,B are the tens. At h=4 use the 12 remaining incidences.
    return min(4, (1 if twotens else 2) * comb(h, 3))


def cut(s, o):
    a, b, c = o
    heavy = comb(a, 2) * total(p.r for p in s.views[o].rows(0) if p.counts[1][2] == 3)
    cost = comb(b, 2) * total(
        (comb(p.counts[1][2], 2) * weight(p)) * p.r for p in s.views[b, a, c].rows(0)
    )
    excess = (
        a * c * total(triples(p, a == b == 10) * p.r for p in s.views[a, c, b].rows(1))
    )
    return cost + 3 * excess - 12 * heavy


def apply(s):
    """Add one count inequality per size order. All degrees may be 1..4."""
    if s.context_sizes != (10, 10, 11):
        raise ValueError("Requires two tens and an eleven")
    if any(max(p.degree()) > 4 for v in s.views.values() for p in v.rows(0)):
        raise ValueError("Requires degree at most four throughout")
    for o in s.views:
        s.pos.append(cut(s, o))
