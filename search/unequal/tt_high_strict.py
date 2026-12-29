"""A stronger floor for the mass omitted from nine rows facing a ten."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations, product
from math import isqrt

from tt_high_minor import (
    EXCEPTION,
    EXTRA,
    SCALE,
    T,
    candidates,
    cases,
    choose,
    dot,
    dual,
    factor,
    gram,
    inv,
    mm,
    ratio,
)

TARGET = Q(887, 100)
STARS = tuple((i, 4, 1) for i in range(4))
LAST = [1] * 5 + [-3] * 4
TRIANGLES = ((0, 1, 1), (0, 2, 1), (1, 2, 1), (3, 4, 1), (3, 5, 1), (4, 5, 1))


def variance():
    gap = Q(299, 40)
    a, b = Q(37, 40), Q(293, 200)
    assert Q(72) < TARGET**2
    assert 1 < b < TARGET and (TARGET - b) ** 2 > 8 * (9 - b * b)
    upper = (
        9 * a
        + 9 * (1 - a * a) / (2 * a)
        - (gap * Q(16, 81) + 9 * (1 - a * a) ** 2) / (2 * a * (a + b) ** 2)
    )
    assert upper < TARGET
    for k in range(10, 16):
        d = k - 7
        coef = Q(10 + d, 4 * k * d)
        assert 2 * coef * d < 1
        assert k - Q(1, 2) - d + coef * d * d >= gap
    assert Q(2 * 16, 16 - 8) == 4 and 9 - Q(1, 2) - Q(4 * 4, 20) >= gap


def large_variance(k, deg):
    return max(20 * u - 10 - sum(max(0, u - k + d) ** 2 for d in deg) for u in range(7, 15)) >= 150


def ordinary(g, h):
    templates = (
        [1] * 10,
        [10] * 9 + [5],
        [19] * 4 + [14] + [19] * 4 + [14],
        [17, 13, 17, 20, 20, 20, 20, 20, 20, 13],
        [19, 18, 18, 19, 14, 20, 20, 20, 20, 14],
        [18, 18, 16, 20, 20, 20, 20, 20, 20, 8],
        [18, 17, 13, 20, 20, 20, 20, 20, 20, 13],
        [18, 20, 20, 20, 13, 20, 20, 20, 17, 13],
    )
    for w in templates:
        value = dual(g, h, choose(g, h, w))
        if value < TARGET:
            return value
    raise AssertionError((g, h))


def deletion(B):
    """Delete the first cycle vertex, known to leave an invertible minor."""
    g = [row[1:] for row in B[1:]]
    h = B[0][1:]
    r = factor(g)
    if r is not None and isqrt(r[0][-1]) ** 2 == r[0][-1]:
        yield g, h


def cycles():
    """When c>=7 and K=9 there are two cycles and a nonempty path."""
    for a in range(3, 5):
        for b in range(a, 10 - a):
            B = [[8 * int(i == j) + 1 for i in range(10)] for j in range(10)]
            for i, j in (
                [(i, (i + 1) % a) for i in range(a)]
                + [(a + i, a + (i + 1) % b) for i in range(b)]
                + [(i, i + 1) for i in range(a + b, 9)]
            ):
                B[i][j] = B[j][i] = -3
            yield from deletion(B)


def singular():
    """A singular deletion of weight six has two triangles."""
    for edges in cases(6):
        g = gram(edges)
        if factor(g) is not None or edges == TRIANGLES:
            continue
        z = (4, 4, 5, 5, -2, -2, -1, -1, -1)
        assert dot(z, [dot(r, z) for r in g]) < 0
    G = gram(TRIANGLES)
    triples = list(combinations_with_replacement((-7, -3, 1, 5, 9), 3))
    for a, b in combinations_with_replacement(triples, 2):
        if sum(a) != sum(b):
            continue
        for c in triples:
            h = list(a + b + c)
            k = 6 + (dot(h, h) - 9) // 8
            deg = [(dot(row, row) - 90 + y * y) // 8 for row, y in zip(G, h)] + [k - 6]
            if max(deg) > k - 6 or k < 8 or large_variance(k, deg):
                continue
            yield from deletion([r + [x] for r, x in zip(G, h)] + [h + [9]])


def realizations(g, h):
    """All sign rows up to a row sign, followed by all orthogonal row sets."""
    d, v = inv(g)
    rows = []
    for tail in product((-1, 1), repeat=8):
        u = (1, *tail)
        y = [dot(r, u) for r in v]
        t = dot(h, y)
        if dot(u, y) == d and abs(t) == d:
            rows.append((u, y, u + (ratio(t, d),)))

    def extend(pool, partial):
        if len(partial) == 9:
            yield tuple(sorted(partial))
            return
        while len(pool) + len(partial) >= 9:
            i = pool.pop()
            y = rows[i][1]
            extendable = [j for j in pool if dot(y, rows[j][0]) == 0]
            yield from extend(extendable, partial + [rows[i][2]])

    yield from extend(list(range(len(rows))), [])


def representative(edges, h):
    g = gram(edges)
    mats = list(realizations(g, h))
    A = mats[0]
    assert mm(zip(*A), A) == [r + [s] for r, s in zip(g, h)] + [h + [9]]
    if edges == EXCEPTION:
        assert len(mats) == 30
        mats.append(tuple(sorted(tuple(r) for r in T)))
        perms = ((0, 1, 2, *p, 9) for p in permutations(range(3, 9)))
    else:
        assert edges == STARS and len(mats) == 24
        perms = ((*p, 4, *q, 9) for p in permutations(range(4)) for q in permutations(range(5, 9)))
    orbit = set()
    for p in perms:
        orbit.add(tuple(sorted(tuple(r[p[0]] * r[j] for j in p) for r in A)))
    assert set(mats) <= orbit
    return A


def shifted(edges, h, weights):
    """At each simplex vertex maximize the shifted estimate over all row signs."""
    A = representative(edges, h)
    U = [r[:9] for r in A]
    d, iv = inv(choose(gram(edges), h, weights))
    scale = 10**5
    L = [[(x * SCALE * scale + d // 2) // d for x in row] for row in mm(mm(U, iv), list(zip(*U)))]
    d, iv = inv(L)
    inv([[5 * scale * int(i == j) - 4 * x for j, x in enumerate(r)] for i, r in enumerate(L)])
    base = Q(sum(iv[i][i] for i in range(9)) * scale, d)
    lt = mm(L, A)
    row = [[x * y for x, y in zip(r, t)] for r, t in zip(lt, A)]
    scaleu = 20 * scale * sum(weights)

    def vertices(row):
        return [[sum(r) - r[j] for r in row] for j in range(10)]

    a = vertices(row)
    am = [dot(r, weights) for r in row]
    worst = 0
    for tail in product((-1, 1), repeat=9):
        eps = (1, *tail)
        r = [[3 * x * y for x, y in zip(s, eps)] for s in lt]
        b = vertices(r)
        bm = [dot(t, weights) for t in r]
        c = vertices([[x * y for x, y in zip(s, eps)] for s in A])
        for j in range(10):
            tot = 0
            for i in range(9):
                x, y, z = a[j][i], b[j][i], c[j][i]

                terms = []
                for sign in (-1, 1):
                    u = am[i] - sign * bm[i]
                    terms.append(
                        4 * scaleu**2 * x
                        - 8 * scaleu * u * (x - sign * y)
                        + 5 * scale * u * u * (90 - 6 * sign * z)
                    )

                tot += max(terms)
            worst = max(worst, tot)
    value = (base + Q(worst, 36 * scale * scaleu**2)) / 2
    assert value < Q(88691, 10000) < TARGET
    print("shifted pairing <=", value)


def check():
    variance()
    exceptional = 0
    for cost in range(3, 7):
        total = skipped = 0
        verified = []
        for k, deg, edges, g, h in candidates(cost, narrow=False):
            total += 1
            if large_variance(k, deg):
                skipped += 1
            elif edges == EXCEPTION and h == EXTRA:
                exceptional += 1
                shifted(edges, h, [3] * 3 + [4] * 6 + [3])
            elif edges == STARS and h == LAST:
                exceptional += 1
                shifted(edges, h, [19] * 4 + [14] + [19] * 4 + [14])
            else:
                verified.append(ordinary(g, h))
        assert max(verified) < Q(88695, 10000) < TARGET
        print("cost", cost, "extensions", total, "variance", skipped, "duals", len(verified))
    assert exceptional == 2
    for family in (cycles, singular):
        values = [ordinary(g, h) for g, h in family()]
        assert len(values) == 1
        print(family.__name__, len(values), "dual")
    floor = (1 - (TARGET - 8) ** 2) / 9
    assert floor == Q(2431, 90000) > Q(27, 1000)
    assert Q(119, 100) - 9 * Q(276, 10000) > (TARGET - Q(79, 10)) ** 2
    print("omitted mass above", floor)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check()
