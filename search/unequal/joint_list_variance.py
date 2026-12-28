"""Subtract the exact mean of each projected list over the root events.

See JOINT_LIST_VARIANCE.md. Use after joint_incidence. No extra variables.
"""

from joint_spectral import degrees, root
from unequal import Form, total


def correction(s, o):
    """100 Gram of (I-A) times the two sums of lists, by reversed degrees."""
    a, b, c = o
    out = [[Form(), Form()], [Form(), Form()]]
    for j, (n, m) in enumerate(((b, c), (c, b))):
        order = n, a, m
        v = s.views[order]
        for d in degrees(v):
            out[j][j].add(root(s, order, d, "t") - root(s, order, d, "w"), 10 * n * d[0] ** 2)
        for p in v.rows(0):
            weight = n * (n - 1) * p.degree()[0] * p.degree(1)[0]
            out[j][j].add(p.inner([2], p.proj(0, 1)), -10 * weight)

    for p in s.views[b, c, a].rows(1):
        weight = b * c * p.degree()[1] * p.degree(1)[1]
        out[0][1].add(p.g[1][2] - p.inner([2], p.proj(0, 2)), 10 * weight)
    out[1][0] = out[0][1]
    return out


def matrix(s, o):
    """Averaged sum of the Grams of all unordered differences."""
    delta = correction(s, o)
    parts = [s.incidence_parts[o, d] for d in degrees(s.views[o])]
    indices = (1, 2, 3, 4, 7, 8)

    def entry(i, j):
        z = o[0] ** 2 * total(T[i][j] - A[i][j] for T, A, _ in parts)
        return z - delta[i - 1][j - 1] if max(i, j) <= 2 else z

    return [[entry(i, j) for j in indices] for i in indices]


def direction(block):
    """Include this rank-one test explicitly for the scalar fitting step."""
    weights = (3, 3, 2, 2, 2, 2)
    return total(
        weights[i] * weights[j] * x for i, row in enumerate(block) for j, x in enumerate(row)
    )


def apply(s):
    old = len(s.ids)
    out = {}
    for o in sorted(s.views):
        if o[1] <= o[2]:
            block = out[o] = matrix(s, o)
            s.blocks.append(block)
            s.pos.append(direction(block))
    if old != len(s.ids):
        raise ValueError("Missing spectral or incidence data")
    return out
