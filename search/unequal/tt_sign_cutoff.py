"""Weighted sign Gram determinant bounds for TT_SIGN_CUTOFF.md."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import isqrt

from tt_high_minor import (
    candidates,
    cases,
    dot,
    extensions,
    factor,
    gram,
    inv,
    mm,
    ratio,
)
from tt_high_strict import TRIANGLES, cycles, deletion

THRESHOLD = Q(868, 100)
LIMIT = 20
SCALE = 10**6


def scalars():
    """Large deletions and the conversion from fourth moment to determinant."""
    for k in range(11, 18):
        d = k - 7
        a = Q(161, 16) - Q(d, 2)
        b = 2 * k * d - Q(2 * k * k, 5)
        lead = Q(1, 2 * k) + a / b
        m = 1 + 2 * k * a / (5 * b)
        n = k - Q(1, 2) + a * (Q(1, 10) + k * k / (25 * b))
        assert n - m**2 / (4 * lead) > THRESHOLD
    assert 36 < 5 * 8 and 10 - 49 / Q(161, 4) > THRESHOLD

    u, b, m = Q(717, 10000), Q(19, 20), Q(13419, 10000)
    assert m**2 + (9 - u - m) ** 2 / 8 > 9 - u**2
    a, d, c = 3 * b * b + 2 * b * m + m * m, 2 * b * (b + m) ** 2, b * b * m * (m + 2 * b)
    assert d > 2 * a * u
    assert u**4 + a * (9 - u**2) - d * (9 - u) + 9 * c < 8 + 16 * THRESHOLD / 81
    for left, right, base, cost in [
        (u, Q(8, 100), Q(60, 100), Q(7, 10)),
        (Q(8, 100), Q(9, 100), Q(58, 100), Q(3, 4)),
    ]:
        v = 1 - base + cost * (1 - base) ** 2
        assert 1 + v + v**2 / 2 + v**3 / 6 + v**4 / 24 + v**5 / 120 > 1 / base
        assert 2 * right - right * right < (1 - base) ** 2
        assert (1 + 2 * cost) * right < 1
        r = left + cost * (2 * left - left * left)
        assert left * (1 - r + r**2 / 2 - r**3 / 6) * 10**10 > LIMIT * 512 * 3**10
    assert 1 + Q(5, 2) + Q(5, 2) ** 2 / 2 + Q(5, 2) ** 3 / 6 + Q(5, 2) ** 4 / 24 + Q(
        5, 2
    ) ** 5 / 120 > Q(100, 9)
    assert Q(91, 100) + 2 * Q(91, 100) ** 2 > Q(5, 2)
    assert Q(1, 16) * 10**10 > LIMIT * 512 * 3**10


def large(k, deg):
    """Lower bound K - 1/2 - m + 161 e / 16 by a simplex tangent."""
    for j in range(1, 11):
        t = 40 * sum(deg[:j]) - 805
        # A rounded scalar is fine. Only the displayed inequality is used.
        z = t // j
        if (
            k - Q(1, 2) - Q(z, 40) - sum(max(0, 40 * d - z) ** 2 for d in deg) * Q(1, 64400)
        ) >= THRESHOLD:
            return True
    return False


def singular():
    """Weight-six deletion with a singular but positive semidefinite Gram."""
    for edges in cases(6):
        g = gram(edges)
        if factor(g) is None and edges != TRIANGLES:
            z = (4, 4, 5, 5, -2, -2, -1, -1, -1)
            assert dot(z, [dot(r, z) for r in g]) < 0
    g = gram(TRIANGLES)
    ts = list(combinations_with_replacement((-7, -3, 1, 5, 9), 3))
    for a, b in combinations_with_replacement(ts, 2):
        if sum(a) != sum(b):
            continue
        for c in ts:
            h = list(a + b + c)
            k = 6 + (dot(h, h) - 9) // 8
            deg = [(dot(r, r) - 90 + y * y) // 8 for r, y in zip(g, h)] + [k - 6]
            if k >= 8 and max(deg) <= k - 6 and not large(k, sorted(deg, reverse=True)):
                yield from deletion([r + [x] for r, x in zip(g, h)] + [h + [9]])


def degree_three():
    """K=10 and max degree three with an invertible maximum-degree deletion."""
    for edges in cases(7):
        if any(sum(w for i, j, w in edges if v in (i, j)) > 3 for v in range(9)):
            continue
        g = gram(edges)
        fact = factor(g)
        if fact is None:
            continue
        piv, a = fact
        root = isqrt(piv[-1])
        if root**2 != piv[-1]:
            continue
        _d, iv = inv(g)
        for h in extensions(g, piv, a, 3):
            if dot(h, h) != 33:
                continue
            if any(dot(row, row) + x * x > 114 for row, x in zip(g, h)):
                continue
            if any(dot(row, h) % (256 * root) for row in iv):
                continue
            yield g, h


def cycle_pair():
    """K=10 and a null vector supported on isolated cycles."""
    for a in range(3, 6):
        for b in range(a, 11 - a):
            other = list(combinations(range(a + b, 10), 2))
            for ws in product((0, 1, 3), repeat=len(other)):
                if sum(ws) != 10 - a - b:
                    continue
                B = [[8 * int(i == j) + 1 for i in range(10)] for j in range(10)]
                for base, n in ((0, a), (a, b)):
                    for i in range(n):
                        j = base + (i + 1) % n
                        B[base + i][j] = B[j][base + i] = -3
                for (i, j), w in zip(other, ws):
                    B[i][j] = B[j][i] = {0: 1, 1: -3, 3: 5}[w]
                yield from deletion(B)


def bases():
    """All nine-row Grams that might have small weighted fourth moment."""
    for c in range(3, 7):
        for k, deg, _, g, h in candidates(c, narrow=False):
            if not large(k, sorted(deg, reverse=True)):
                yield g, h
    yield from degree_three()
    yield from cycle_pair()
    yield from cycles()
    yield from singular()


def orient(G):
    """Only signed simultaneous row/column permutations are performed."""
    idx = sorted(range(10), key=lambda i: sorted(map(abs, G[i])))
    signs = {}
    for i in idx:
        if i not in signs:
            signs[i] = 1
        for j in idx:
            if j not in signs and G[i][j]:
                signs[j] = signs[i] * (1 if G[i][j] > 0 else -1)
    return tuple(tuple(G[i][j] * signs[i] * signs[j] for j in idx) for i in idx)


def completions(g, h, limit):
    """Add the missing sign row, filtering by its cofactor expansion."""
    d, iv = inv(g)
    root = isqrt(d)
    assert d == root**2
    cof = [ratio(dot(r, h), root) for r in iv] + [-root]
    b = [r + [t] for r, t in zip(g, h)] + [h + [9]]
    for t in product((1, -1), repeat=9):
        z = (1, *t)
        y, rem = divmod(abs(dot(z, cof)), 512)
        if not rem and 10 <= y <= limit:
            yield y, orient([[v + x * u for v, u in zip(r, z)] for r, x in zip(b, z)])


def instances(limit=LIMIT):
    seen = set()
    for g, h in bases():
        for y, G in completions(g, h, limit):
            if G not in seen:
                seen.add(G)
                yield y, [list(r) for r in G]


def rows(H, y):
    """All possible rows of an invertible binary sign matrix with column Gram H."""
    d, M = inv(H)
    assert d == (512 * y) ** 2
    r = [1] * 10
    v = [sum(x) for x in M]
    a = sum(v)
    for k in range(512):
        # Gray code changes a single sign after each quadratic-form test.
        if a == d:
            yield tuple(r)
        if k == 511:
            break
        i = ((k + 1) & -(k + 1)).bit_length()
        a += 4 * (M[i][i] - r[i] * v[i])
        r[i] = -r[i]
        t = 2 * r[i]
        v = [x + t * u for x, u in zip(v, M[i])]


def ordinary(H):
    """Approximate the positive square root by rounded Newton iterations."""
    R = [[3 * SCALE * int(i == j) for j in range(10)] for i in range(10)]
    for _ in range(5):
        d, v = inv(R)
        N = mm(H, v)
        R = [
            [
                (2 * d * R[i][j] + (N[i][j] + N[j][i]) * SCALE**2 + 2 * d) // (4 * d)
                for j in range(10)
            ]
            for i in range(10)
        ]
    return R


def trial(H, rs, R):
    """Accept an exact nuclear upper bound or return the minimizing indices."""
    d, v = inv(R)
    a, b, *_ = sorted((R[i][i], i) for i in range(10))
    c, e, *_ = sorted((dot(x, u), x) for x, u in zip(rs, mm(rs, v)))
    t = sum(dot(x, u) for x, u in zip(H, v))
    U = sum(R[i][i] for i in range(10))
    if (10000 * U - 7569 * a[0] - 2431 * b[0]) * d + (
        10000 * t - 7569 * c[0] - 2431 * e[0]
    ) * SCALE**2 < 540000 * d * SCALE:
        return None
    return a[1], b[1], c[1], e[1]


def corrected(H, rs):
    """Try rational witnesses until the exact inequality passes."""
    R = ordinary(H)
    for it in range(100):
        out = trial(H, rs, R)
        if out is None:
            return it
        a, b, c, e = out
        # Move along a congruence-scaled negative subgradient, rounded to integers.
        den = 4 * SCALE * (64 + it * 8)
        R = [
            [
                R[i][j]
                + (
                    3 * R[i][a] * R[a][j]
                    + R[i][b] * R[b][j]
                    - SCALE**2 * (3 * c[i] * c[j] + e[i] * e[j])
                    + den // 2
                )
                // den
                for j in range(10)
            ]
            for i in range(10)
        ]
    return -1


def check():
    scalars()
    cnt = Counter()
    for y, H in instances():
        rs = list(rows(H, y))
        if len(rs) < 10:
            cnt["insufficient"] += 1
            continue
        n = corrected(H, rs)
        cnt[n] += 1
        if n < 0:
            print("FAILED", y, H, flush=True)
    print(cnt, flush=True)
    assert cnt == {0: 15384, 1: 163, 2: 10, "insufficient": 107}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
