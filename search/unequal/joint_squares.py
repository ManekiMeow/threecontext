"""Incidences of two- and three-fold intersections between the tens."""

from joint_cert import A
from unequal import total


def apply(s, *, selected=False, full=False):
    if s.context_sizes != A:
        raise ValueError("Requires two tens and an eleven")
    rows = list(s.views[A].rows(0))
    if any(p.degree()[0] > 4 for p in rows):
        raise ValueError("Requires degree at most four between the tens")

    def count(k, pred=lambda p: True):
        # Both tens combined, unordered.
        return 90 * total(p.r for p in rows if p.counts[1][2] == k and pred(p))

    two = count(2)
    three = count(3)
    incl = count(3, lambda p: 3 in (p.degree()[0], p.degree(1)[0]))
    light = count(2, lambda p: 3 in (p.degree()[0], p.degree(1)[0]))
    s.pos.extend([3 * two - three, two + light - 3 * incl])
    if selected or full:
        if any(k not in (3, 4) for v in s.views.values() for p in v.rows(0) for k in p.degree()):
            raise ValueError("The selected-pair result requires degrees three and four throughout")
        if full:
            s.pos.append(two - three)
        if selected:
            s.pos.append(2 * s.one - count(3, lambda p: p.counts[2][2] == 3))
    s.dedup()
