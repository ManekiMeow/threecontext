"""Exact minor and weighted trace bounds for TT_HIGH_MINOR.md. Standard library only."""

from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations, product
from math import isqrt

TARGET = Q(222, 25)
SCALE = 10**6
EXCEPTION = ((0, 1, 1), (1, 2, 3))
EXTRA = [5, 1, -3, 1, 1, 1, 1, 1, 1]


def variance():
    """Common large-variance cut and the cases discharged analytically."""
    gap = Q(137, 20)
    a, b = Q(93, 100), Q(29, 20)
    assert Q(72) < TARGET**2
    assert 1 < b < TARGET and (TARGET - b) ** 2 > 8 * (9 - b * b)
    upper = (
        9 * a
        + 9 * (1 - a * a) / (2 * a)
        - (gap * Q(16, 81) + 9 * (1 - a * a) ** 2) / (2 * a * (a + b) ** 2)
    )
    assert upper < TARGET
    for k in range(10, 15):
        d = k - 6
        coef = Q(10 + d, 4 * k * d)
        assert 2 * coef * d < 1
        assert k - Q(1, 2) - d + coef * d * d >= gap
    assert Q(2 * 15, 15 - 7) < 4 and 8 - Q(1, 2) - Q(3 * 4, 20) >= gap
    # F >= c0 + c1 * alpha + c2 * alpha**2 when K=9 and at most two d=3.
    c0 = Q(13, 2) + Q(4, 18) + Q(7, 16)
    c1 = -1 + Q(4, 18) - Q(7, 8)
    c2 = Q(1, 18) + Q(7, 4) + Q(7, 16)
    assert c0 - c1 * c1 / (4 * c2) >= gap


@cache
def component(edges):
    """Relabel a connected component, grouping equal incident weight lists."""
    vertices = sorted({v for i, j, w in edges for v in (i, j)})
    incident = {v: tuple(sorted(w for i, j, w in edges if v in (i, j))) for v in vertices}
    labels = [
        permutations(i for i in vertices if incident[i] == group)
        for group in sorted(set(incident.values()))
    ]

    def relabel(blocks):
        order = {v: i for i, v in enumerate(t for part in blocks for t in part)}
        return tuple(
            sorted((min(order[i], order[j]), max(order[i], order[j]), w) for i, j, w in edges)
        )

    return len(vertices), min(map(relabel, product(*labels)))


def canonical(edges):
    edges = list(edges)
    parts = []
    while edges:
        first = edges.pop()
        used = set(first[:2])
        block = [first]
        while True:
            for e in edges:
                if used.intersection(e[:2]):
                    used.update(e[:2])
                    block.append(e)
                    edges.remove(e)
                    break
            else:
                break
        parts.append(component(tuple(sorted(block))))
    result = []
    offset = 0
    for n, part in sorted(parts, reverse=True):
        result.extend((offset + i, offset + j, w) for i, j, w in part)
        offset += n
    return tuple(result)


@cache
def cases(cost):
    """All changes of a given total weight on nine vertices, up to relabelling."""
    if cost == 0:
        return ((),)
    good = set()
    for w in (1, 3, 6):
        if w > cost:
            continue
        for edges in cases(cost - w):
            n = max((j + 1 for i, j, t in edges), default=0)
            for i, j in combinations(range(min(9, n + 2)), 2):
                if not any((a, b) == (i, j) for a, b, t in edges):
                    good.add(canonical((*edges, (i, j, w))))
    return tuple(sorted(good))


def gram(edges):
    g = [[8 * int(i == j) + 1 for j in range(9)] for i in range(9)]
    for i, j, w in edges:
        g[i][j] = g[j][i] = {1: -3, 3: 5, 6: -7}[w]
    return g


def ratio(a, b):
    q, r = divmod(a, b)
    assert r == 0
    return q


def factor(g):
    """Bareiss elimination. Return leading minors and transformed lower triangle."""
    a = [row[:] for row in g]
    piv = [1]
    for k in range(9):
        if a[k][k] <= 0:
            return None
        for i in range(k + 1, 9):
            for j in range(k + 1, 9):
                a[i][j] = ratio(a[i][j] * a[k][k] - a[i][k] * a[k][j], piv[-1])
        piv.append(a[k][k])
    return piv, a


def extensions(g, piv, a, max_extra):
    """Build h one entry at a time, checking all bordered leading minors."""

    def rec(h, z, p, weight):
        i = len(h)
        if i == 9:
            if p == 0:
                yield h
            return
        for y in (1, -3, 5, -7, 9):
            w = weight + (y * y - 1) // 8
            if max_extra is not None and w > max_extra:
                continue
            if any(abs(h[j] - y) > 9 - g[j][i] or abs(h[j] + y) > 9 + g[j][i] for j in range(i)):
                continue
            v = y
            for j in range(i):
                v = ratio(v * piv[j + 1] - a[i][j] * z[j], piv[j])
            minor = ratio(p * piv[i + 1] - v * v, piv[i])
            if minor >= 0:
                yield from rec(h + [y], z + [v], minor, w)

    yield from rec([], [], 9, 0)


def dot(x, y):
    return sum(u * v for u, v in zip(x, y, strict=True))


def mm(x, y):
    yt = list(zip(*y, strict=True))
    return [[dot(row, col) for col in yt] for row in x]


def inv(g):
    """Return determinant and adjugate. Check positive definiteness."""
    n = len(g)
    assert all(g[i][j] == g[j][i] for i, j in combinations(range(n), 2))
    a = [row[:] + [int(i == j) for j in range(n)] for i, row in enumerate(g)]
    last = 1
    for i in range(n):
        pivot = a[i][i]
        assert pivot > 0
        for j in range(n):
            if j == i:
                continue
            u = a[j][i]
            a[j] = [ratio(pivot * y - u * x, last) for x, y in zip(a[i], a[j], strict=True)]
        last = pivot
    adj = [row[n:] for row in a]
    assert mm(g, adj) == [[last * int(i == j) for j in range(n)] for i in range(n)]
    return last, adj


def candidates(cost, *, narrow=True):
    for edges in cases(cost):
        g = gram(edges)
        fact = factor(g)
        if fact is None:
            # At lower costs the deleted minor must be nonsingular.
            assert cost == 6
            continue
        piv, a = fact
        root = isqrt(piv[-1])
        if root**2 != piv[-1]:
            continue
        d, iv = inv(g)
        assert d == root**2
        twins = [
            (i, j)
            for i, j in combinations(range(9), 2)
            if all(g[i][k] == g[j][k] for k in range(9) if k not in (i, j))
        ]
        limit = 3 if narrow and cost == 6 else None
        for h in extensions(g, piv, a, limit):
            if any(h[i] > h[j] for i, j in twins):
                continue
            last = (dot(h, h) - 9) // 8
            k = cost + last
            deg = [(dot(row, row) - 90 + y * y) // 8 for row, y in zip(g, h)] + [last]
            assert sum(deg) == 2 * k
            if k < 8 or max(deg) > last:
                continue
            if any(dot(row, h) % (256 * root) for row in iv):
                continue
            yield k, deg, edges, g, h


def large_variance(k, deg):
    # 20 times the lower bound on F.
    return max(20 * u - 10 - sum(max(0, u - k + d) ** 2 for d in deg) for u in range(7, 15)) >= 137


def choose(g, h, w):
    """Find a dual by four rounded Newton steps. Only the final matrix matters."""
    b = [*g, h]
    u = mm(zip(*[[t * x for x in row] for row, t in zip(b, w)]), b)
    R = [[SCALE * x for x in row] for row in g]
    for _ in range(4):
        d, iv = inv(R)
        N = mm(mm(u, iv), g)
        r = 2 * d * sum(w)
        R = [
            [(R[i][j] * r + (N[i][j] + N[j][i]) * SCALE**2 + r) // (2 * r) for j in range(9)]
            for i in range(9)
        ]
    return R


def dual(g, h, R):
    d, iv = inv(g)
    t = Q(sum(dot(x, y) for x, y in zip(R, iv)), d * SCALE)
    d, iv = inv(R)
    b = [*g, h]
    c = [dot(x, y) for x, y in zip(b, mm(b, iv))]
    return (t + Q((sum(c) - min(c)) * SCALE, 9 * d)) / 2


def bound(g, h):
    templates = (
        [1] * 10,
        [10] * 9 + [5],
        [19] * 4 + [14] + [19] * 4 + [14],
        [17, 13, 17, 20, 20, 20, 20, 20, 20, 13],
        [17, 19, 12, 20, 20, 20, 20, 20, 20, 12],
    )
    for w in templates:
        value = dual(g, h, choose(g, h, w))
        if value < TARGET:
            return value
    raise AssertionError((g, h))


# fmt: off
T = [
    [1, 1, 1,-1,-1, 1, 1, 1, 1, 1],
    [1, 1, 1, 1, 1,-1,-1, 1, 1, 1],
    [1, 1, 1, 1, 1, 1, 1,-1,-1, 1],
    [1,-1, 1, 1, 1, 1, 1, 1, 1,-1],
    [1,-1, 1,-1,-1,-1,-1,-1,-1,-1],
    [1,-1,-1, 1,-1, 1,-1, 1,-1, 1],
    [1,-1,-1, 1,-1,-1, 1,-1, 1, 1],
    [1,-1,-1,-1, 1, 1,-1,-1, 1, 1],
    [1,-1,-1,-1, 1,-1, 1, 1,-1, 1],
]
L100 = [
    [103, -3, -3, -9,  9,  0,  0,  0,  0],
    [ -3,103, -3, -9,  9,  0,  0,  0,  0],
    [ -3, -3,103, -9,  9,  0,  0,  0,  0],
    [ -9, -9, -9,108, 15,  0,  0,  0,  0],
    [  9,  9,  9, 15,108,  0,  0,  0,  0],
    [  0,  0,  0,  0,  0,101, -5, -5, -5],
    [  0,  0,  0,  0,  0, -5,101, -5, -5],
    [  0,  0,  0,  0,  0, -5, -5,101, -5],
    [  0,  0,  0,  0,  0, -5, -5, -5,101],
]
# fmt: on


def shifted():
    """The exceptional matrix needs both the signed and unsigned row identities."""
    assert mm(zip(*T), T) == [r + [s] for r, s in zip(gram(EXCEPTION), EXTRA)] + [EXTRA + [9]]
    d, v = inv(L100)
    inv([[125 * int(i == j) - x for j, x in enumerate(r)] for i, r in enumerate(L100)])
    base = Q(sum(v[i][i] for i in range(9)) * 100, d)
    lt = mm(L100, T)
    row = [[x * y for x, y in zip(r, t)] for r, t in zip(lt, T)]
    scale = 72 * 100

    # a and b at q0 and the ten extreme points, multiplied by scale.
    def vertices(row):
        return [[8 * (sum(r) - r[j]) for r in row] for j in range(10)]

    target = [6, 6, 6, 8, 8, 8, 8, 8, 8, 6]
    a = vertices(row)
    am = [dot(r, target) for r in row]
    assert min(min(x) for x in a) > 0
    worst = 0
    for tail in product((-1, 1), repeat=9):
        eps = (1, *tail)
        r = [[3 * x * y for x, y in zip(s, eps)] for s in lt]
        b = vertices(r)
        bm = [dot(t, target) for t in r]
        slopes = [ratio(x - abs(y), 2) for x, y in zip(am, bm)]
        for aj, bj in zip(a, b):
            red = sum(
                2 * u * (x - (abs(y) if u >= 0 else (y if z >= 0 else -y))) - u * u
                for u, x, y, z in zip(slopes, aj, bj, bm)
            )
            worst = max(worst, 20 * scale * sum(aj) - red)
    value = (base + Q(worst, 20 * scale**2)) / 2
    assert value < Q(8878, 1000) < TARGET
    print("exceptional pairing <=", value)


def check():
    variance()
    exceptional = 0
    for cost in range(3, 7):
        total = skipped = 0
        verified = []
        for k, deg, edges, g, h in candidates(cost):
            total += 1
            if large_variance(k, deg):
                skipped += 1
            elif edges == EXCEPTION and h == EXTRA:
                exceptional += 1
                shifted()
            else:
                verified.append(bound(g, h))
        assert max(verified) < Q(88794, 10000) < TARGET
        print(
            "cost",
            cost,
            "minors",
            len(cases(cost)),
            "extensions",
            total,
            "variance",
            skipped,
            "duals",
            len(verified),
        )
    assert exceptional == 1
    floor = (1 - (TARGET - 8) ** 2) / 9
    assert floor == Q(47, 1875) > Q(1, 40)
    print("probability above", floor)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check()
