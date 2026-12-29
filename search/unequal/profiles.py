"""Unequal-size Venn diagrams for a smallest positive three-context example."""

from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product
from math import comb

CASES = ((10, 10, 10), (10, 10, 11), (10, 10, 12), (10, 11, 11))


@cache
def orders(shape):
    return sorted(set(permutations(shape)))


@cache
def cap(targets, degrees):
    """Exact bound on 10 p. No lower bound on an individual p is assumed."""
    ranges = [(max(0, Q(k + 9 - n, 9)), min(Q(k, 9), 1)) for n, k in zip(targets, degrees)]
    best = Q(0)
    for x, y in product(*[(None, lo, hi) for lo, hi in ranges]):
        f = (Q(1) - (x or 0) - (y or 0)) / (1 + (x is None) + (y is None))
        xs = tuple(f if v is None else v for v in (x, y))
        if min(*xs, f) > 0 and all(lo <= v <= hi for v, (lo, hi) in zip(xs, ranges)):
            best = max(best, 10 / (1 / xs[0] + 1 / xs[1] + 1 / f))
    return min(best, Q(2, 5)) if 1 in degrees else best


def room(n, s, k):
    """Can s events of an n-event source be confined to k target columns?"""
    if not s:
        return True
    m = s + 10 - n
    return k >= max(1, m + int(2 <= m <= 8))


def rectangle(a, b, x, y):
    return not x or not y or room(a, x, b - y) and room(b, y, a - x)


def supply(n, available, lo, hi):
    return sum(
        min(k, (n - 9) * 25 // 16) if i == 1 else k
        for i in range(lo, min(available, hi) + 1)
        for k in (comb(available, i),)
    )


@cache
def types(shape, lo, hi, minimal=True):
    a, b, c = shape
    out = []
    for d, e in product(range(lo, min(b, hi + 1)), range(lo, min(c, hi + 1))):
        if not rectangle(b, c, d, e):
            continue
        if minimal and (d > supply(b, c - e, lo, hi) or e > supply(c, b - d, lo, hi)):
            continue
        if cap((b, c), (d, e)):
            out.append((d, e))
    return tuple(out)


def cells(n, a, b):
    for common in range(max(0, a + b - n), min(a, b) + 1):
        yield (a - common, b - common, common)


@cache
def uniform_type(shape, t):
    a, b, c = shape
    i, j = t
    r = 1 - Q(i, b) - Q(j, c)
    return r > 0 and Q(b, i) + Q(c, j) + 1 / r <= a


def diagrams(shape, lo=1, hi=12, maximal=True, uniform=False):
    """Yield (destination, adjacency, Venn cells) in the order (A,B,C)."""
    a, b, c = shape

    def eligible(o):
        return [
            t
            for t in types(o, lo, hi, maximal)
            if (not maximal or t != (1, 1)) and (not uniform or uniform_type(o, t))
        ]

    first = eligible(shape)
    for d, h in product(first, repeat=2):
        if a == 10 and min(d) == min(h) == 1:
            continue
        for y, z in product(cells(b, d[0], h[0]), cells(c, d[1], h[1])):
            if uniform:
                if a <= 11 and not min(*y[:2], *z[:2]):
                    continue
                if a == 10 and (b % 10 or c % 10) and y[2] + z[2] == 0:
                    continue
            if maximal and not (y[0] * z[1] or y[1] * z[0]):
                continue
            if maximal and (bool(y[0]) != bool(z[1]) or bool(y[1]) != bool(z[0])):
                continue
            if not room(a, 2, sum(y)) or not room(a, 2, sum(z)):
                continue
            if not rectangle(b, c, sum(y), z[2]) or not rectangle(b, c, y[2], sum(z)):
                continue
            if maximal and (
                z[2] > supply(c, b - sum(y), lo, hi) or y[2] > supply(b, c - sum(z), lo, hi)
            ):
                continue
            yield 0, False, ((0, 0, 0), y, z)
    for d, h in product(first, eligible((b, a, c))):
        for z in cells(c, d[1], h[1]):
            if (
                rectangle(b, c, d[0], z[2])
                and rectangle(a, c, h[0], z[2])
                and (z[2] or not maximal)
            ):
                yield 1, False, ((0, h[0], 0), (d[0], 0, 0), z)
            if z[2] or d[0] == h[0] == 1:
                continue
            if maximal and 1 in (d[0], h[0]) and sum(z) != c:
                continue
            yield 1, True, ((0, h[0] - 1, 0), (d[0] - 1, 0, 0), z)


def sym(shape, dest, edge, n):
    a, b, c = shape
    for flip in (False, True):
        v = tuple((y, x, m) for x, y, m in n) if flip else n
        if not dest:
            yield (shape, 0, edge, v), flip, False
            yield ((a, c, b), 0, edge, (v[0], v[2], v[1])), flip, True
        elif flip:
            yield ((b, a, c), 1, edge, (v[1], v[0], v[2])), True, False
        else:
            yield (shape, 1, edge, v), False, False


def catalog(shape, *args):
    return {(o, *r) for o in orders(shape) for r in diagrams(o, *args)}


def counts(shape, *args):
    records = catalog(shape, *args)
    left = records.copy()
    stats = [0, 0, 0]
    while left:
        k = left.pop()
        stats[k[1] + k[2]] += 1
        for key, _, _ in sym(*k):
            assert key in records
            left.discard(key)
    return len(records), sum(stats), stats


if __name__ == "__main__":
    for shape in CASES:
        for lo, hi in [(1, 12), (2, 12), (3, 12), (3, 4), (1, 3)]:
            print(shape, (lo, hi), counts(shape, lo, hi))
