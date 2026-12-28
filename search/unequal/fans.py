"""Exact bounds on the degree of the double-pair graph in a uniform ten.

An active edge means that its endpoints have at least two common neighbors
in each opposite context. The checked pair table forces both counts to be two.
"""

import gzip
import json
from itertools import combinations_with_replacement, product
from pathlib import Path

from local import SHAPE, check, verdict
from profiles import diagrams
from unequal import Bank, Form, total

FILE = Path(__file__).with_name("fans.json.gz")
# For three type (4,4) events in a fan, the two outside members
# share h neighbors per side, of which b,c also meet the center.
ALLOWED = ((1, 1, 1), (1, 0, 1), (1, 1, 0), (2, 1, 2), (2, 2, 1))


def parts(n, d, e, f, h):
    """The seven nonempty masks, with the center in the low bit."""
    for t in range(3):
        q = (d - 4 + t, e - 2 - h + t, 2 - t, f - 2 - h + t, 2 - t, h - t, t)
        if min(q) >= 0 and sum(q) <= n:
            yield q


def triples(records):
    same = set()
    for o, dest, _, n in records:
        if o != SHAPE or dest:
            continue
        d, e = (tuple(t[j] + t[2] for t in n[1:]) for j in (0, 1))
        m, l = n[1][2], n[2][2]
        same.add((d, e, m, l))
    doubles = {(d, e) for d, e, m, l in same if m == l == 2}
    for (d, e), (k, f) in product(doubles, repeat=2):
        if k != d or e > f:
            continue
        for de, df, m, l in same:
            if de != e or df != f:
                continue
            for b, c in product(
                *(parts(SHAPE[i + 1], d[i], e[i], f[i], h) for i, h in enumerate((m, l)))
            ):
                yield (d, e, f), b, c


def sides(n, common, inner):
    """Fix intersections on the three pairs of outer events.
    Reconstruct exact masks by subtraction in descending set size.
    """
    for four, outer in product(range(3), repeat=2):
        s = [0] * 16
        s[15] = four
        s[14] = outer
        for k, r, q in zip((6, 10, 12), common, inner, strict=True):
            s[k + 1] = q - four
            s[k] = r - q - outer
        for k in (3, 5, 9):
            s[k] = 2 - sum(s[l] for l in range(16) if l & k == k)
        for k in (1, 2, 4, 8):
            s[k] = 4 - sum(s[l] for l in range(16) if l & k == k)
        if min(s) >= 0 and sum(s) <= n:
            yield tuple(s[1:])


def stars():
    # Permuting the three outer vertices induces all permutations
    # of their three unordered pairs.
    for t in combinations_with_replacement(ALLOWED, 3):
        u, b, c = zip(*t)
        yield from product(sides(10, u, b), sides(11, u, c))


def gram(k, b, c):
    """Ten times the Gram of psi, k marked roots, and sums over cells."""
    s = Bank(SHAPE)
    r = s.one
    g = [[10 * r] + [r] * k] + [[r] + [r if i == j else Form() for j in range(k)] for i in range(k)]
    groups = {}
    for side, q in enumerate([b, c], 1):
        for m, num in enumerate(q, 1):
            if not num:
                continue
            j = len(g)
            w = s.var("w", j)
            s.eq.append(SHAPE[side] * w - 10 * num * r)
            row = [w] + [s.var("e", j, i) if m & (1 << i) else Form() for i in range(k)]
            for (p, t), h in groups.items():
                row.append(s.var("e", j, h) if side != p and not m & t else Form())
            for i, z in enumerate(row):
                g[i].append(z)
            g.append(row + [w])
            groups[side, m] = j
        for i in range(k):
            s.eq.append(r - total(g[1 + i][j] for (p, t), j in groups.items() if p == side))
    s.blocks = [g]
    return s


def problems(records=None):
    # Even on actual support, all oriented same-ten profiles are covered.
    raw = {x for x in diagrams(SHAPE, 1, 12, False, True) if x[0] == 0}
    maximal = {x for x in diagrams(SHAPE, 1, 12, True, True) if x[0] == 0}
    if not raw <= maximal:
        raise ValueError("coverage")
    if records is None:
        records = check()
    for degrees, b, c in sorted(triples(records)):
        h, h2 = b[5] + b[6], c[5] + c[6]
        if degrees == ((4, 4),) * 3 and h == h2 and (h, b[6], c[6]) in ALLOWED:
            continue
        yield 3, b, c
    for b, c in sorted(stars()):
        yield 4, b, c


def generate():
    from generate import solve, round_dual

    for key in problems():
        s = gram(*key)
        cert = round_dual(s, solve(s))
        if not verdict(s, cert):
            raise ValueError(key)
        yield cert


def replay():
    counts = {3: 0, 4: 0}
    with gzip.open(FILE) as f:
        for key, cert in zip(problems(), json.load(f), strict=True):
            if not verdict(gram(*key), cert):
                raise ValueError(key)
            counts[key[0]] += 1
    print("verified fan exclusions", counts)


if __name__ == "__main__":
    replay()
