"""Joint degree-class populations at (10,10,11), conditional on the sum16 bounds."""

from itertools import product

from joint_population import rows
from unequal import Form

# Classes are (33,34,43,44) in A,B,C. Interchange of A,B also exchanges
# the two coordinates of the degree pair in C.
CLASSES = tuple((side, d) for side in range(3) for d in product((3, 4), repeat=2))
FLIP = (4, 5, 6, 7, 0, 1, 2, 3, 8, 10, 9, 11)


def reverse(v):
    return tuple(v[i] for i in FLIP)


def inventories(*, u=None, qmax=15, qmin=10):
    """Class counts up to A,B interchange. u is the number of edges AB minus 30."""
    if u not in (None, 2, 3, 4) or not 10 <= qmin <= qmax <= 15:
        raise ValueError("Check u in 2..4 and q interval in 10..15")
    for x, v, w in product(range(2, 5), range(6), range(6)):
        if u is not None and x != u:
            continue
        if not qmin <= 2 * x + v + w + 6 <= qmax:
            continue
        for g, j, h in product(range(4), range(4), range(2)):
            if g + j > 3:
                continue
            n = (
                7 - x - v + g,
                3 + v - g,
                x - g,
                g,
                7 - x - w + j,
                3 + w - j,
                x - j,
                j,
                11 - v - w + h,
                w - h,
                v - h,
                h,
            )
            if min(n) >= 0 and n <= reverse(n):
                yield n


def _masses(s, n, weight):
    """Unconditional class masses on this population atom, in its canonical order."""
    out = [Form() for _ in CLASSES]
    for side in range(3):
        ks = [k for k in range(4 * side, 4 * side + 4) if n[k]]
        last = max(ks, key=lambda k: n[k])
        rem = 10 * weight
        for k in ks:
            if k != last:
                out[k] = s.var("inventory_mass", n, k)
                rem.add(out[k], -1)
        out[last] = rem
        for k in ks:
            # Universal t<=10/9. In a ten t>1/4 by the two-tens minor bound.
            s.pos.append(4 * out[k] - n[k] * weight if side < 2 else out[k])
            s.pos.append((10 * n[k]) * weight - 9 * out[k])
    return out


def _couple(s, gram, choices, marked):
    # Prepend the constant column to the count vector.
    counts = [None] + [(label, 0) for label in CLASSES]
    lhs = [[2 * gram[x, y] for y in counts] for x in counts]
    if marked:
        marks = [[2 * gram[x, (label, 1)] for label in CLASSES] for x in counts]
    for n in choices:
        weight = s.var("inventory", n)
        s.pos.append(weight)
        if marked:
            t = _masses(s, n, weight)
            opp = reverse(t)
        x, y = (1, *n), (1, *reverse(n))
        for i in range(len(counts)):
            for j in range(i, len(counts)):
                k = x[i] * x[j] + y[i] * y[j]
                if k:
                    lhs[i][j].add(weight, -k)
            if marked:
                for j in range(len(CLASSES)):
                    if x[i]:
                        marks[i][j].add(t[j], -x[i])
                    if y[i]:
                        marks[i][j].add(opp[j], -y[i])
    s.eq.extend(row[j] for i, row in enumerate(lhs) for j in range(i, len(counts)))
    if marked:
        s.eq.extend(r for row in marks for r in row)


def apply(s, *, u=None, qmax=15, qmin=10, marked=False):
    """Retain the sum16 range, or restrict it for a conditional test."""
    if s.context_sizes != (10, 10, 11) or any(
        k not in (3, 4) for v in s.views.values() for p in v.rows(0) for k in p.degree()
    ):
        raise ValueError("Requires (10,10,11) with degrees in {3,4}")
    old = len(s.ids)
    gram, _ = rows(s)
    if len(s.ids) != old:
        raise ValueError("Missing population coordinates. Use after joint.extend.")
    _couple(s, gram, inventories(u=u, qmax=qmax, qmin=qmin), marked)
