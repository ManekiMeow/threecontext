"""Deficits of the third-context neighborhoods of a four-cycle. See JOINT_TRIPLES.md."""

from math import comb

from unequal import Form, total


def union(s, o, complement):
    """Sum over unordered pairs and choices of two common neighbors."""
    a, _, c = o
    out = Form()
    for p in s.views[o].rows(0):
        m = p.counts[1][2]
        if m < 2:
            continue
        mass = total(p.g[j][j] for j, (side, _) in enumerate(p.cells, 3) if side == 2)
        deficit = 10 * sum(p.counts[2]) * p.r - 9 * mass
        if complement:
            deficit = 10 * (c - 9) * p.r - deficit
        out.add(deficit, comb(a, 2) * comb(m, 2))
    return out


def rows(s):
    for a, b, c in sorted(s.views):
        if a <= b:
            yield (a, b, c), union(s, (b, a, c), True) - union(s, (a, b, c), False)


def apply(s):
    s.pos.extend(row for _, row in rows(s))
