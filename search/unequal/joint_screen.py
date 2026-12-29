"""Cheaper necessary conditions on 31-event maximal pair profiles."""

from fractions import Fraction as Q
from functools import cache
from math import comb
from joint_catalog import marks, prune, records, stats
from profiles import cap

SHAPE = (10, 10, 11)


@cache
def upper(o, d):
    """Bound t_i = 10 p_i at a single event."""
    a, b, c = o
    t = cap((b, c), d)
    if 2 in d:
        t = min(t, Q(22090, 23425))
    if 3 in d:
        t = min(t, Q(710, 640))
    for x, y, i, j in [(b, c, *d), (c, b, *d[::-1])]:
        if a == 10 and x - i < 3:
            return Q(0)
        if a == x == 10 and i >= 6:
            t = min(t, {6: Q(91, 100), 7: Q(68, 100)}[i])
        if y != 10:
            continue
        m = x - i
        t = min(t, {1: Q(1, 12), 2: Q(59, 200), 3: Q(5, 8), 4: Q(22, 25), 5: Q(132, 125)}.get(m, 2))
        if m == 3 and j == 1:
            t = min(t, Q(191, 500))
        if m == 5 and j == 4:
            t = min(t, Q(1013, 1000))
    return t


def direct(r):
    o, dest, edge, n = r
    xy = list(marks(r))
    for k, d in xy:
        if upper(k, d) <= (Q(2431, 9000) if k[0] == 10 else 0):
            return False
    if dest:
        return True
    (_, d), (_, h) = xy
    if o[0] == 10:
        if min(o[1] - d[0], o[2] - d[1]) <= 3 and min(o[1] - h[0], o[2] - h[1]) <= 3:
            return False
        for x, y in zip(d, h):
            if sorted((x, y)) == [1, 2]:
                return False
        if sum(upper(k, e) for k, e in xy) < Q(10, 9):
            return False
    elif max(d) + max(h) > 16:
        return False
    return True


@cache
def mass_budget(source, count, forced, pools, miss, lo, hi):
    """Tail mass supply for one cell, looking at just one target."""
    m0, m1, m2, m3 = pools
    allfree = sum(pools)
    total = Q(0)
    left = count
    for degree in reversed(range(lo, hi + 1)):
        k = degree - forced
        if k < 0 or k > allfree:
            continue
        num = comb(allfree, k)
        if miss & 1:
            num -= comb(m0 + m2, k)
        if miss & 2:
            num -= comb(m0 + m1, k)
        if miss == 3:
            num += comb(m0, k)
        if degree == 1:
            num = min(num, 25 * (source - 9) // 16)
        take = min(num, left)
        total += take * {1: Q(2, 5), 2: Q(22090, 23425), 3: Q(710, 640)}.get(degree, Q(10, 9))
        left -= take
        if not left:
            return total
    return Q(-1)


def groups(r):
    o, dest, edge, n = r
    home = (0, dest)
    for x, a in enumerate(o):
        sizes = (a - home.count(x) - sum(n[x]), *n[x])
        for bits, count in enumerate(sizes):
            if count:
                yield x, bits, count


def budget(r, x, bits, count, lo, hi):
    """An event in context x sees precisely the marks given by bits."""
    o, dest, edge, n = r
    home = (0, dest)
    bound = Q(10 * count, 9)
    for y, b in enumerate(o):
        if x == y:
            continue
        z = 3 - x - y
        forced = sum(int(k == y and bits >> j & 1) for j, k in enumerate(home))
        pools = (
            b - home.count(y) - sum(n[y]),
            *(u if not bits & mask else 0 for mask, u in enumerate(n[y], 1)),
        )
        miss = 0
        for j, k in enumerate(home):
            if k == z and not bits >> j & 1 and not (edge and bits >> (1 - j) & 1):
                miss |= 1 << j
        bound = min(bound, mass_budget(o[x], count, forced, pools, miss, lo, hi))
    return bound


def valid(r, lo, hi):
    totals = [Q(0)] * 3
    for x, (k, d) in zip((0, r[1]), marks(r), strict=True):
        totals[x] += upper(k, d)
    for x, bits, count in groups(r):
        bound = budget(r, x, bits, count, lo, hi)
        if bound < 0:
            return False
        totals[x] += bound
    return min(totals) >= 10


def screened(lo, hi):
    rows = records(SHAPE, lo, hi)
    return prune({r for r in rows if direct(r) and valid(r, lo, hi)})


if __name__ == "__main__":
    for lo, hi in [(3, 4), (2, 4), (2, 5), (1, 5), (2, 6), (1, 11)]:
        print(lo, hi, stats(records(SHAPE, lo, hi)), stats(screened(lo, hi)), flush=True)


def apply(s, lo, hi):
    """Apply after joint covariance on the screened 31-event model."""
    import mixed_high_budget
    import mixed_high_pair
    import mixed_high_tens
    from joint_covariance import moment
    from joint_spectral import pair

    if s.context_sizes != SHAPE:
        raise ValueError("Requires (10,10,11)")
    old = len(s.ids)
    mixed_high_budget.apply(s)
    mixed_high_pair.apply(s)
    mixed_high_tens.apply(s)
    for o, v in s.views.items():
        a, b, c = o
        for dest in (0, 1):
            for p in v.rows(dest):
                r = (o, dest, bool(p.edges), p.counts)
                f, t, w = p.r, p.g[1][1], p.g[2][2]
                y = pair(s, o, p, "product")
                h = moment(s, o, p)
                (left, d), (right, e) = marks(r)
                L, H = upper(left, d), upper(right, e)
                n, m = L.as_integer_ratio()
                u, z = H.as_integer_ratio()
                s.pos.extend(
                    [
                        n * f - m * t,
                        n * t - m * h,
                        n * w - m * y,
                        n * (u * f - z * w) - m * (u * t - z * y),
                    ]
                )
                if a == 10:
                    R = 9000 * t - 2431 * f
                    Q1 = 9000 * h - 2431 * t
                    Q2 = 9000 * y - 2431 * w
                    s.pos.extend([R, Q2, n * R - m * Q1, u * R - z * Q2])
                if a == 11 and not dest:
                    s.pos.extend([9000 * (t + w) - 2431 * f, 9000 * (h + y) - 2431 * t])
                for side in (1, 2):
                    if o[side] == 10:
                        missing = o[3 - side] - d[2 - side]
                        M = p.inner([0], p.neighbours(side))
                        s.pos.append(5 * max(1, missing - 1) * f - 9 * t - 3 * M)
                for x, bits, count in groups(r):
                    if bits:
                        j = p.cell(x, bits)
                        mass = p.g[j][j]
                    else:
                        mass = 10 * f
                        for j, k in enumerate(p.colours, 1):
                            if k == x:
                                mass.add(p.g[j][j], -1)
                        for j, (k, mask) in enumerate(p.cells, 3):
                            if k == x:
                                mass.add(p.g[j][j], -1)
                    if o[x] == 10 or count >= 2:
                        s.pos.append(9000 * (o[x] - 9) * mass - 2431 * count * f)
                    bound = budget(r, x, bits, count, lo, hi)
                    if bound < Q(10 * count, 9):
                        s.pos.append(bound.numerator * f - bound.denominator * mass)
    if len(s.ids) != old:
        raise ValueError("Missing variables, build with covariance")
    s.dedup()
