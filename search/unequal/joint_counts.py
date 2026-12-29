"""Counting and mass constraints for the unequal joint moments."""

from itertools import permutations
from math import comb
from fractions import Fraction
from functools import cache

from unequal import total, Form
from joint_density import cap


@cache
def budget(a, count, need, free, lo, hi):
    """Bound 10 times the combined probability of count distinct neighbor lists.

    Each list must include need marked positions and has free optional positions.
    """
    left, bound = count, Fraction()
    for k in reversed(range(lo, min(hi, need + free) + 1)):
        if k < need:
            continue
        supply = comb(free, k - need)
        if k == 1:
            supply = min(supply, 25 * (a - 9) // 16)
        n = min(left, supply)
        bound += n * {1: Fraction(2, 5), 2: Fraction(22090, 23425), 3: Fraction(710, 640)}.get(
            k, Fraction(10, 9)
        )
        left -= n
        if not left:
            break
    return None if left else bound


def cell_caps(v, p, lo, hi):
    """A member of a cell avoids all neighbors of the marks it sees."""
    o = v.context_sizes
    for j, (side, mask) in enumerate(p.cells, 3):
        size = p.counts[side][mask - 1]
        for target in range(3):
            if side == target:
                continue
            need = sum(1 for i, c in enumerate(p.colours) if c == target and mask & (1 << i))
            free = o[target] - p.colours.count(target)
            free -= sum(n for bits, n in enumerate(p.counts[target], 1) if bits & mask)
            upper = budget(o[side], size, need, free, lo, hi)
            if upper is None:
                yield -1 * p.r
            elif upper < Fraction(10 * size, 9):
                yield upper.numerator * p.r - upper.denominator * p.g[j][j]


def one_step(p):
    return sum(sorted(n[:2]) == [0, 1] for n in p.counts[1:])


def far(p):
    return not any(n[2] for n in p.counts)


def local(s, v, lo, hi, minimal):
    a, b, c = v.context_sizes
    for dest in (0, 1):
        for p in v.rows(dest):
            m, n = cap(v, p.degree())
            s.pos.append(m * p.r - n * p.g[1][1])
            if minimal:
                s.pos.extend(cell_caps(v, p, lo, hi))
            if dest or a != 10:
                continue
            t = p.g[1][1] + p.g[2][2]
            if minimal and one_step(p):
                s.pos.append(8 * p.r - 5 * t if one_step(p) == 1 else 73 * p.r - 50 * t)
            if p.counts[1][2] == b - 5:
                s.pos.append(1090 * p.r - 711 * t if b == 10 else 8 * p.r - 5 * t)


def limits(a, b):
    if a == b == 10:
        return 30, 47
    if {a, b} == {10, 11}:
        return 28, None
    return (26 if 10 in (a, b) else 0), None


def conditional(s, v, d, minimal):
    a, b, c = v.context_sizes
    A = list(v.rows(0, d))
    B = list(v.rows(1, d))
    C = list(s.views[a, c, b].rows(1, d[::-1]))
    for weighted in (False, True):

        def f(p):
            return p.g[1][1] if weighted else p.r

        root = total(f(p) for p in A)

        def count(side, test):
            if not side:
                return int(test(d)) * root + (a - 1) * total(f(p) for p in A if test(p.degree(1)))
            return (b if side == 1 else c) * total(
                f(p) for p in (B if side == 1 else C) if test(p.degree(1))
            )

        for x, y, i in [(a, b, 0), (b, c, 1)]:
            lo, hi = limits(x, y)
            edges = b * total(p.degree(1)[i] * f(p) for p in B)
            if lo:
                s.pos.append(edges - lo * root)
            if hi:
                s.pos.append(hi * root - edges)
            if x == y == 10:
                for side in (i, i + 1):
                    s.pos.append(count(side, lambda h: h[i] <= 4) - root)
                large = count(i, lambda h: h[i] >= 4) + count(i + 1, lambda h: h[i] >= 4)
                different = count(i, lambda h: h[i] != 4) + count(i + 1, lambda h: h[i] != 4)
                s.pos.extend([large - root, different - 2 * root])
        for side, source, target, axis in ((0, a, b, 0), (1, b, a, 0), (1, b, c, 1), (2, c, b, 1)):
            if source == 10 or source == 11 and target == 10:
                s.pos.append(
                    (4 if source == 10 else 6) * root - count(side, lambda h: h[axis] <= 2)
                )
        if a == 10:
            s.pos.append(6 * root - count(0, lambda h: min(h) <= 2))
            s.pos.append((b - 2 - d[0]) * root - (a - 1) * total(f(p) for p in A if far(p)))
            s.pos.append(root - (a - 1) * total(f(p) for p in A if p.counts[1][2] == b - 5))
            s.pos.append(b * total(f(p) for p in B if p.edges and p.degree(1)[1] >= 2) - root)
            if minimal:
                s.pos.append(root - (a - 1) * total(f(p) for p in A if one_step(p)))

    r = total(p.r for p in A)
    t = total(p.g[1][1] for p in A)
    if a == 10:
        s.pos.append(t - b * total(p.g[1][2] for p in B if p.edges and p.degree(1)[1] == 1))

    # Simplex estimates for the first neighborhood.
    if d[0] == 2:
        costB = c * total(p.g[2][2] for p in C if p.counts[2][2] == 2)
        costA = (a - 1) * total(p.g[2][2] for p in A if p.counts[1][2] == 2)
        s.pos.append(552250 * r - 585625 * t - 3696 * costB - 48336 * costA)
    if d[0] == 3:
        mass = b * total(p.g[2][2] for p in B if p.edges)
        cost = (a - 1) * total(comb(p.counts[1][2], 2) * p.g[2][2] for p in A)
        s.pos.append(4000 * r - 950 * mass - 825 * t - 128 * cost)


def apply(s, lo=1, hi=100, *, minimal=True, require_leaf=False, high=None):
    """High is an ordered pair of sizes and a degree threshold (inclusive)."""
    for o, v in s.views.items():
        a, b, c = o
        local(s, v, lo, hi, minimal)
        for d in sorted({p.degree() for p in v.rows(0)}):
            conditional(s, v, d, minimal)
        if a == 10:
            s.pos.append(10 * s.one - a * (a - 1) * total(p.r for p in v.rows(0) if far(p)))
            s.pos.append(
                2 * s.one - a * (a - 1) * total(p.r for p in v.rows(0) if p.counts[1][2] == b - 5)
            )
            if minimal:
                s.pos.append(2 * s.one - a * (a - 1) * total(p.r for p in v.rows(0) if one_step(p)))
    leaf, heavy = Form(), Form()
    for a, b, c in permutations(s.context_sizes):
        v = s.views[a, b, c]
        if require_leaf:
            leaf.add(total(p.r for p in v.rows(0) if 1 in p.degree()), a)
        if high is not None and (a, b) == high[:2]:
            heavy.add(total(p.r for p in v.rows(0) if p.degree()[0] >= high[2]), a)
    if require_leaf:
        s.pos.append(leaf - 2 * s.one)
    if high is not None:
        s.pos.append(heavy - s.one)
