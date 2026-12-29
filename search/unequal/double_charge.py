"""Double-pair fan bounds for relative error at most 1/50."""

import gzip
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

import fans
import wider
from local import verdict
from profiles import sym
from robust import fan, mass, pair
from unequal import Bank, Form, total

D = 50
FILE = Path(__file__).with_suffix(".json.gz")
DIGITS = ((34, 34), (34, 43), (34, 44), (34, 53), (35, 43), (35, 44), (35, 53), (43, 44), (44, 44))
DOUBLE = {(divmod(a, 10), divmod(b, 10)) for a, b in DIGITS}


def needed(labels, b, c):
    """Test only fans inconsistent with the local incidence rules."""
    d, e, f = (10 * a + i for a, i in labels)
    u, v = b[-1], c[-1]
    if d in (34, 35):
        return u * v < 2 or 34 in (e, f)
    if d == 44:
        if (e, f) == (43, 43):
            return u * v < 2
        if (e, f) == (43, 44):
            return bool(u and not v) or sum(b[-2:]) == sum(c[-2:]) == 2
    return False


def simple(b, c):
    s = fan(3, b, c, D)
    g = s.blocks[0]
    j = 4
    for n, counts in ((10, b), (11, c)):
        e = j + sum(int(x > 0) for x in counts)
        w = 10 * s.one - total(g[i][i] for i in range(j, e))
        mass(s, w, n, n - sum(counts), D)
        j = e
    return s


def projected(b, c):
    """Add each mark projected to each incident cell's event span."""
    s = Bank(fans.SHAPE)
    k = len(b).bit_length()
    state = (-1, -1, -1)
    roots = [(0, i, 0) for i in range(k)]
    cells = [
        (side, m, 0) for side, counts in enumerate([b, c], 1) for m, d in enumerate(counts, 1) if d
    ]
    pr = [(side, m, i + 1) for side, m, _ in cells for i in range(k) if m >> i & 1]
    L = [state] + roots + cells + pr

    def p(x):
        return s.one if x == state else s.var("norm", x)

    def dot(x, y):
        if x > y:
            return dot(y, x)
        if x == y:
            return p(x)
        a, m, i = x
        t, n, j = y
        if a < 0:
            return p(y) if not j else dot((0, j - 1, 0), (t, n, 0))
        if a == 0:
            if not t or not n >> m & 1:
                return Form()
            if j == m + 1:
                return p(y)
            if j:
                return dot((t, n, m + 1), y)
        else:
            if a == t and m != n:
                return Form()
            if a != t and m & n:
                return Form()
            if a == t and not i:
                return dot(state, y)
        return s.var("g", x, y)

    G = [[dot(x, y) for x in L] for y in L]
    s.blocks.append(G)
    for x in roots + cells:
        a, m, i = x
        num = [None, b, c][a][m - 1] if a else 1
        s.pos.extend(
            [
                (D + 1) * num * s.one - D * fans.SHAPE[a] * p(x),
                D * fans.SHAPE[a] * p(x) - (D - 1) * num * s.one,
            ]
        )
    for h in [1, 2]:
        for x in roots:
            s.eq.append(p(x) - total(dot(x, u) for u in cells if u[0] == h))
    for i, (side, counts) in enumerate([(10, b), (11, c)], 1):
        w = s.one - total(s.var("norm", (i, m, 0)) for m, k in enumerate(counts, 1) if k)
        n = side - sum(counts)
        s.pos.extend([(D + 1) * n * s.one - D * side * w, D * side * w - (D - 1) * n * s.one])
    return s


def check_degrees():
    # Above each of these minimal excluded types, both neighbourhood
    # masses exceed the residual mass. The reciprocal sum increases.
    if wider.TYPES != ((3, 3), (3, 4), (3, 5), (4, 3), (4, 4), (5, 3)):
        raise ValueError("types")
    low = Fraction(D - 1, D)
    if low / 10 <= Fraction(2209, 23425) or 2 * low / 11 <= Fraction(8, 45):
        raise ValueError("simplex or chain")
    for i, j in [(3, 6), (4, 5), (5, 4), (6, 3)]:
        x = low * i / 10
        y = low * j / 11
        z = 1 - x - y
        if not (0 < z < min(x, y) and low * (1 / x + 1 / y + 1 / z) > 10):
            raise ValueError("sector", i, j)


def outer(labels, b, c):
    d, e, f = (10 * a + i for a, i in labels)
    if d != 44 or e < 43 or f > 44 or b[-1] * c[-1]:
        return None
    return (e, f), (sum(b[-2:]), sum(c[-2:]), b[-1], c[-1])


def sides(n, types, common, inner):
    """Four marks. For each pair of leaves give total and center intersections."""
    for four, outer in product(range(3), range(5)):
        s = [0] * 16
        s[15], s[14] = four, outer
        for k, u, q in zip((6, 10, 12), common, inner, strict=True):
            s[k + 1] = q - four
            s[k] = u - q - outer
        for k in (3, 5, 9):
            s[k] = 2 - sum(s[l] for l in range(16) if l & k == k)
        for k, e in zip((1, 2, 4, 8), (44, *types), strict=True):
            s[k] = divmod(e, 10)[n - 10] - sum(s[l] for l in range(16) if l & k == k)
        if min(s) >= 0 and sum(s) <= n:
            yield tuple(s[1:])


def stars(allowed):
    # Two red leaves always have intersecting rectangles.
    for types in [(44, 44, 44), (43, 44, 44)]:
        for t in product(*(sorted(allowed[key]) for key in combinations(types, 2))):
            if types[0] == 44 and tuple(sorted(t)) != t:
                continue
            if types[0] == 43 and t[0] > t[1]:
                continue
            m, n, u, v = zip(*t)
            yield from product(sides(10, types, m, u), sides(11, types, n, v))


def systems():
    check_degrees()
    live = set()
    for (d, e, m, n), q in wider.entries():
        if (yield "pair", pair(q, D, complement=True)):
            continue
        if min(m, n) >= 2 and ((m, n) != (2, 2) or (d, e) not in DOUBLE):
            raise ValueError(d, e, m, n)
        live.update(t[0] for t in sym(*q))
    allowed = {(43, 43): set(), (43, 44): set(), (44, 44): set()}
    for labels, b, c in sorted(fans.triples(live)):
        item = outer(labels, b, c)
        if needed(labels, b, c) or item:
            if (yield "triple", simple(b, c)):
                continue
            if needed(labels, b, c):
                if not (yield "projection", projected(b, c)):
                    raise ValueError(labels, b, c)
            else:
                allowed[item[0]].add(item[1])
    for b, c in stars(allowed):
        if (yield "star", fan(4, b, c, D)):
            continue
        if not (yield "star projected", projected(b, c)):
            raise ValueError("star", b, c)


def run(generate=False):
    if generate:
        from generate import round_dual, solve

        certs = []
    else:
        certs = json.loads(gzip.decompress(FILE.read_bytes()))
    it = systems()
    counts = Counter()
    ok = None
    idx = 0
    while True:
        try:
            label, s = it.send(ok)
        except StopIteration:
            break
        if generate:
            z = solve(s)
            cert = round_dual(s, z) if z.z[0] < -1e-8 else None
            if cert and not verdict(s, cert):
                cert = None
            certs.append(cert)
        cert = certs[idx]
        ok = cert is not None
        if ok and not verdict(s, cert):
            raise ValueError(label, idx)
        if ok:
            counts[label] += 1
        idx += 1
    if len(certs) != idx:
        raise ValueError("coverage")
    if generate:
        FILE.write_bytes(gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0))
    print("verified", dict(counts))


if __name__ == "__main__":
    import sys

    run("--generate" in sys.argv)
