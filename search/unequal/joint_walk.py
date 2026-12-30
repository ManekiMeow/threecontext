"""Count two-step walks with a marked initial event. See JOINT_WALK.md."""

from joint_covariance import moment
from joint_edge_totals import NAMES
from unequal import total


def marks(s, o, p, reverse=False):
    """Common root statistics available when the middle or the endpoint is marked."""
    a, t, b = o
    order = (a, b, t) if reverse else o
    sides = (2, 1) if reverse else (1, 2)
    result = [p.r, p.g[1][1], moment(s, order, p)]
    result.extend(p.inner([0], p.neighbours(side)) for side in sides)
    for side in sides:
        if p.colours[1] == side:
            result.append(None)
        else:
            col = p.proj(0, side)
            result.append(p.inner(col, col))
    return result


def sides(s):
    """Both orders at the two targets are used even if they have equal sizes."""
    for o, v in sorted(s.views.items()):
        a, t, b = o
        other = s.views[a, b, t]
        for d in sorted({p.degree() for p in v.rows(0)}):
            first = [(p, marks(s, o, p)) for p in v.rows(1, d) if p.edges]
            same = [(p, marks(s, o, p)) for p in v.rows(0, d)]
            cross = [(p, marks(s, o, p, True)) for p in other.rows(1, d[::-1])]
            for j, field in enumerate(NAMES):
                if j == 5:
                    continue
                x = t * total((p.degree(1)[0] - 1) * m[j] for p, m in first)
                y = (a - 1) * total(p.counts[1][2] * m[j] for p, m in same)
                yield (o, d, "back", field), x, y
                if j == 6:
                    continue
                x = t * total(p.degree(1)[1] * m[j] for p, m in first)
                y = b * total(p.counts[2][2] * m[j] for p, m in cross)
                yield (o, d, "across", field), x, y


def equations(s):
    for key, x, y in sides(s):
        yield key, x - y


def apply(s):
    old = len(s.ids)
    s.eq.extend(row for _, row in equations(s))
    if len(s.ids) != old:
        raise ValueError("Install pair probabilities and covariance moments first.")
