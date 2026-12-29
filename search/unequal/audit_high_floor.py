"""Reconstruct the sign matrices in AUDIT_HIGH_FLOOR.md and check H < 8.85435.

Default run imports no model or previous floor program. Optional --compare
checks the old necessary pair catalogue against the direct reconstructions.
Run with python3 -B -S audit_high_floor.py.
"""

from fractions import Fraction as Q
from itertools import product
from sys import argv

TARGET = Q("8.85435")
GAP = Q("8.6")


def analytic():
    # Bound tr sqrt(M) from tr M = 9 and tr((M-I)^2) >= 16*GAP/81.
    a, b = Q(".92"), Q("1.494")
    assert 1 < b < TARGET and (TARGET - b)**2 > 8 * (9 - b*b)
    upper = 9*a + 9*(1-a*a)/(2*a) - (16*GAP/81 + 9*(1-a*a)**2)/(2*a*(a+b)**2)
    assert upper < TARGET
    # c >= 7 and K >= 14, or c >= 8 and K in {12, 13}.
    for k in range(12, 18):
        d = k - (8 if k < 14 else 7)
        assert d <= 10 and (10+d) <= 2*k
        assert k - Q(1, 2) - d + Q((10+d)*d, 4*k) >= GAP
    assert 2*18 < 5*(18-10) and 4*(44-2*18) <= 36
    assert 11 - Q(1, 2) - Q(36, 20) >= GAP
    assert 11 - Q(1, 2) - Q(12, 7) >= GAP
    assert (1 - (TARGET - 8)**2)/9 > Q(3, 100)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def degrees(n, total, high):
    """Nonincreasing partitions, with zeros, in n positions."""
    if n == 0:
        if total == 0:
            yield ()
        return
    for v in range(min(high, total), -1, -1):
        if total > n*v:
            break
        for tail in degrees(n-1, total-v, v):
            yield (v,) + tail


def bases(c):
    """Retained columns. Sort by decreasing degree, then by earlier weights."""
    wt = [[0]*9 for _ in range(9)]
    entry = {0: 1, 1: -3, 3: 5, 6: -7}

    def rec(i, left):
        if i == 9:
            yield tuple(tuple(entry[x] if k != j else 9 for k, x in enumerate(r))
                        for j, r in enumerate(wt))
            return
        prev = None
        tie = [False]*9
        for j in range(i+1, 9):
            key = d[j], tuple(wt[a][j] for a in range(i))
            tie[j] = prev == key
            prev = key

        def extend(j, v):
            if j == 9:
                if v == 0:
                    yield from rec(i+1, left)
                return
            for w in (0, 1, 3, 6):
                if w > min(v, left[j]):
                    break
                if tie[j] and w < wt[i][j-1]:
                    continue
                left[j] -= w
                wt[i][j] = wt[j][i] = w
                yield from extend(j+1, v-w)
                left[j] += w

        yield from extend(i+1, left[i])

    for d in degrees(9, 2*c, c if c < 7 else (6 if c == 7 else 3)):
        yield from rec(0, list(d))


def twins(G, i, j):
    return all(r[i] == r[j] for k, r in enumerate(G) if k not in (i, j))


def permutation(G):
    """Only for stable counts. Any permutation would preserve coverage."""
    degrees = [dot(r, r) for r in G]

    def order(prefix, left):
        if not left:
            yield prefix
            return
        keys = {i: (degrees[i], tuple(G[j][i] for j in prefix)) for i in left}
        best = max(keys.values())
        skip = []
        for i in left:
            if keys[i] == best and not any(twins(G, i, j) for j in skip):
                yield from order(prefix+(i,), left-{i})
                skip.append(i)

    p = max(order((), set(range(9))), key=lambda p: apply(G, p))
    assert sorted(p) == list(range(9))
    return p


def apply(G, p):
    return tuple(tuple(G[j][i] for i in p) for j in p)


def earlier(c):
    """Optional cross-check only. Use one fixed permutation per old G."""
    from tt_high_minor import candidates
    seen = {}
    pairs = set()
    for _, _, _, g, h in candidates(c, narrow=False):
        G = tuple(map(tuple, g))
        if G not in seen:
            p = permutation(G)
            seen[G] = apply(G, p), p
        H, p = seen[G]
        y = [h[i] for i in p]
        for i in range(9):
            for j in range(i):
                if y[j] > y[i] and twins(H, i, j):
                    y[j], y[i] = y[i], y[j]
        pairs.add((H, tuple(y)))
    return pairs


def realize(G):
    """All square sign realizations of G with first column +1 and sorted rows."""
    def rec(rows, j):
        if j == 9:
            yield rows
            return

        def choose(i, pool, need):
            if i == 9:
                if not any(need):
                    yield from rec(pool, j+1)
                return
            for val in (-1, 1):
                if i and rows[i-1] == rows[i] and val < pool[-1][-1]:
                    continue
                r = rows[i]
                rem = tuple(x-val*y for x, y in zip(need, r, strict=True))
                if all(abs(x) <= 8-i for x in rem):
                    yield from choose(i+1, pool+(r+(val,),), rem)

        yield from choose(0, (), G[j][:j])

    yield from rec(((1,),)*9, 1)


def product_matrix(A, B):
    cols = list(zip(*B, strict=True))
    return [[dot(r, c) for c in cols] for r in A]


def combine(x, A, y, B):
    return [[x*u + y*v for u, v in zip(r, s, strict=True)]
            for r, s in zip(A, B, strict=True)]


def adj(A):
    """Return determinant and adjugate by fraction-free elimination."""
    I = [[int(i == j) for i in range(9)] for j in range(9)]
    a = [r+s for r, s in zip(A, I, strict=True)]
    den = 1
    for i, pivot in enumerate(a):
        p = pivot[i]
        assert p > 0
        for j, r in enumerate(a):
            if j != i:
                row = [p*x-r[i]*y for x, y in zip(r, pivot, strict=True)]
                assert all(x % den == 0 for x in row)
                a[j] = [x//den for x in row]
        den = p
    R = [r[9:] for r in a]
    assert product_matrix(A, R) == [[den*t for t in r] for r in I]
    return den, R


def dual(T, weights, lam=None):
    """The rational matrix L = (5I+10M+M²)/(I+10M+5M²) at the trial weights."""
    mass = sum(weights)
    I = [[mass**2 * (i == j) for i in range(9)] for j in range(9)]
    M = product_matrix([[v*u for v, u in zip(r, weights, strict=True)] for r in T],
                       list(zip(*T, strict=True)))
    M2 = product_matrix(M, M)
    A = combine(1, combine(1, I, 10*mass, M), 5, M2)
    B = combine(1, combine(5, I, 10*mass, M), 1, M2)
    da, RA = adj(A)
    db, RB = adj(B)
    base = Q(sum(dot(r, s) for r, s in zip(A, RB, strict=True)), db)
    LT = product_matrix(product_matrix(RA, B), T)  # scaled by da
    diag = [dot(r, s) for r, s in zip(zip(*T), zip(*LT), strict=True)]
    if lam is None:
        return (base + Q(sum(diag)-min(diag), 9*da))/2

    # L < lam I. Both A and B are polynomials in a real symmetric matrix.
    n, m = lam.as_integer_ratio()
    adj(combine(n, A, -m, B))
    return base, da, LT, diag


def vertices(T, weights, lam, data, eps):
    """Maximize over all row signs separately at each deficit vertex."""
    base, da, LT, diag = data
    n, m = lam.as_integer_ratio()
    b = 20*sum(weights)*da
    values = [m*b*b*(sum(diag)-v) for v in diag]
    for r, s in zip(T, LT, strict=True):
        choices = []
        for theta in (1, -1):
            z = [v-3*theta*e for v, e in zip(r, eps, strict=True)]
            rho = [x*y for x, y in zip(z, s, strict=True)]
            a = dot(weights, rho)
            f, g = -2*m*a*b, n*da*a*a
            t = [f*v + g*u*u for v, u in zip(rho, z, strict=True)]
            tc = sum(t)
            choices.append([tc-x for x in t])
        for j, v in enumerate(zip(*choices, strict=True)):
            values[j] += max(v)
    return [(base + Q(x, 9*m*da*b*b))/2 for x in values]


def shifted(T, d):
    """For a hard column-sign choice, reevaluate at revised trial weights."""
    if max(d) >= 6:
        w, lam, m = [max(8, 80-4*max(0, x-2)) for x in d], Q(37, 20), 10
    elif max(d) == 5:
        w, lam, m = [18 if x == 5 else 20 for x in d], Q(3, 2), 20
    elif d.count(4) == 4:
        w, lam, m = [39 if x == 4 else 50 for x in d], Q(5, 4), 5
    else:
        w, lam, m = [4 if x == 4 else 5 for x in d], Q(5, 4) if min(d) else Q(3, 2), 10
    data = dual(T, w, lam)
    cache = {}
    worst = Q(0)
    for tail in product((-1, 1), repeat=9):
        eps = (1,) + tail
        values = vertices(T, w, lam, data, eps)
        if max(values) >= TARGET:
            hot = tuple(x > Q("8.853") for x in values)
            if hot not in cache:
                r = sum(hot)
                v = [9*r*(m-1)*y + sum(w)*(r-t) for y, t in zip(w, hot, strict=True)]
                cache[hot] = v, dual(T, v, lam)
            v, updated = cache[hot]
            values = vertices(T, v, lam, updated, eps)
        worst = max(worst, max(values))
    return worst


def ordinary(T, degrees):
    for a, b in ((4, 2), (9, 2), (9, 3)):
        weights = [max(8, 80-a*max(0, d-b)) for d in degrees]
        value = dual(T, weights)
        if value < TARGET:
            return value
    table = (20, 20, 20, 20, 19, 18, 17, 9, 7)
    return dual(T, [table[min(8, d)] for d in degrees])


def check(c):
    grams = {apply(G, permutation(G)) for G in bases(c)}
    direct = set()
    square = pairs = ordinary_count = shifted_count = shifted_signs = 0
    max_ordinary = max_shifted = Q(0)
    for G in grams:
        ties = [(i, j) for i in range(9) for j in range(i) if twins(G, i, j)]
        initial = [(dot(r, r)-89)//8 for r in G]
        assert sum(initial) == 2*c
        covered = set()
        special = set()
        for U in realize(G):
            square += 1
            cols = list(zip(*U, strict=True))
            assert product_matrix(cols, U) == list(map(list, G))
            for signs in product((-1, 1), repeat=8):
                # Choose the last entry for even parity.
                v = signs + (1-2*(signs.count(-1) % 2),)
                h = tuple(dot(v, col) for col in cols)
                if h in covered or any(h[i] < h[j] for i, j in ties):
                    continue
                w = [(x*x-1)//8 for x in h]
                deg = [d+y for d, y in zip(initial, w, strict=True)] + [sum(w)]
                k = c + sum(w)
                if max(deg) > deg[-1] or (c >= 7 and k >= 14) or (c >= 8 and k >= 12):
                    continue
                T = tuple(r+(x,) for r, x in zip(U, v, strict=True))
                if h not in special:
                    pairs += 1
                    direct.add((G, h))
                    # 20 times the lower bound on D from completing squares.
                    if any(20*u-10-sum(max(0, u-k+d)**2 for d in deg) >= 20*GAP
                           for u in range(7, 15)):
                        covered.add(h)
                        continue
                    a = ordinary(T, deg)
                    if a < TARGET:
                        ordinary_count += 1
                        max_ordinary = max(max_ordinary, a)
                        covered.add(h)
                        continue
                    shifted_count += 1
                    special.add(h)
                b = shifted(T, deg)
                assert b < TARGET
                max_shifted = max(max_shifted, b)
                shifted_signs += 1

    assert len(direct) == pairs
    if "--compare" in argv and 3 <= c <= 6:
        old = earlier(c)
        assert direct <= old
        print("  earlier", len(old), "missing", len(direct-old), "extra", len(old-direct))
    print(c, len(grams), square, pairs, ordinary_count, shifted_count, shifted_signs,
          int(max_ordinary*10**6), int(max_shifted*10**6), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    analytic()
    print("c bases squares pairs ordinary shifted shifted_signs ordinary_max_1e6 shifted_max_1e6")
    for cost in range(9):
        check(cost)
