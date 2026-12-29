"""Variable degree and coefficient versions of the correlation inequalities."""

from math import comb

from unequal import total


def limits(s, o):
    a, b, c = o

    def top(w, k):
        return max(p.degree()[k] for p in s.views[w].rows(0))

    return top(o, 0), top((b, a, c), 0), top((b, a, c), 1)


def reach(p, c, f):
    """Minimum support in C of the common B list of two A marks."""
    m = p.counts[1][2]
    return max(0, *(c - e - (d - m) * f for d, e in (p.degree(), p.degree(1))))


def reward(p, c, f, k, double):
    """Guaranteed row contribution after charging z>=3 to cross pairs."""
    m = p.counts[1][2]
    if m < 3:
        return 0
    size = reach(p, c, f)
    if double:
        bonus = 4 * size
    elif m == 3:
        bonus = 2 * max(0, 2 * size - m * f)
    else:
        bonus = m * max(0, size - f)
    return k * comb(m, 2) + bonus


def cost(p, k, double):
    """Upper bound after including all A pairs instead of only heavy ones."""
    D = p.degree()[1] + p.degree(1)[1]
    return comb(p.counts[1][2], 2) * max(
        0, k + (1 + int(double)) * D - 4 * p.counts[2][2]
    )


def charge(p, a, b, d, e, double):
    """Cross pair in the order A,C,B. Return the charge before halving."""
    h = p.counts[2][2]
    z = min(h, d - 1)
    if z < 3:
        return 0
    # Partners avoid c and need at least three incidences into H.
    n = max(0, a - 1 - p.degree(1)[0])
    inc = min(h * (e - 1), n * z)
    # A B triple has at most e-1 A contacts by distinct lists in B.
    u = max(0, e - 2)
    if a == b == 10:
        u = min(u, 1 if max(d, e) <= 4 else 2)
    count = min(inc // 3, n, u * comb(h, 3))
    if double:
        return 4 * count
    # Convex maximum with budget inc and individual upper bound z.
    q, r = divmod(inc, z)
    return min(q * z * (z - 1) + (r * (r - 1) if r >= 3 else 0), 6 * u * comb(h, 3))


def cut(s, o, k, double=False):
    a, b, c = o
    d, e, f = limits(s, o)
    left = comb(a, 2) * total(
        reward(p, c, f, k, double) * p.r for p in s.views[o].rows(0)
    )
    right = comb(b, 2) * total(
        cost(p, k, double) * p.r for p in s.views[b, a, c].rows(0)
    )
    both = (
        a
        * c
        * total(charge(p, a, b, d, e, double) * p.r for p in s.views[a, c, b].rows(1))
    )
    return 2 * (right - left) + both


def apply(s, *, simple=(2, 4, 5), double=(-4, -2, 0)):
    """Use only the maximal-extension catalogue. No degree restriction."""
    if s.context_sizes != (10, 10, 11):
        raise ValueError("Requires two tens and an eleven")
    for o in s.views:
        for mode, grid in ((False, simple), (True, double)):
            for k in grid:
                s.pos.append(cut(s, o, k, mode))
