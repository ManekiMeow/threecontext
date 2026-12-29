"""Small arithmetic proof of the classical order-eleven determinant bound."""

from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import isqrt, lcm, prod

from tt_sign_upper import det


TARGET = (320 * 1024) ** 2


def parts(n, least=1):
    if n == 0:
        yield ()
    for i in range(least, n + 1):
        for p in parts(n - i, i):
            yield (i, *p)


def weight(i):
    return Q(i, 8 + 4 * i)


def block(p):
    t = sum(map(weight, p))
    d = 8 ** (sum(p) - len(p)) * prod(8 + 4 * i for i in p) * (1 - t)
    assert d == int(d) and d > 0
    return int(d)


def bounds():
    upper = []
    for n in range(10):
        upper.append(max(map(block, parts(n))))
        if n >= 2:
            assert upper[n] > 64 * upper[n - 2]
    assert 64 * upper[9] < TARGET
    for p in parts(9):
        loss = max(0, 4 * sum(map(weight, p)) - 1)
        assert 0 <= loss <= 5
        assert (96 - 12 * loss) * block(p) <= TARGET


@cache
def outer(p):
    """Scaled loss matrix on all possible single-row attachments."""
    w = [weight(h) for h in p]
    t = sum(w)
    x = list(product((-1, 3), repeat=len(p)))
    a = [sum(i * j for i, j in zip(w, r)) for r in x]
    g = [
        [sum(h * i * j for h, i, j in zip(w, r, s)) + u * v / (1 - t) for s, v in zip(x, a)]
        for r, u in zip(x, a)
    ]
    den = lcm(*(c.denominator for r in g for c in r))
    y = [[int(den * c) for c in r] for r in g]
    return den, y, max(11 * den - r[i] for i, r in enumerate(y))


def graph(n, edges):
    g = [[11 if i == j else -1 for i in range(n)] for j in range(n)]
    for i, j in edges:
        g[i][j] = g[j][i] = 3
    return g


def connected_five():
    """Order a connected nonclique starting with an induced three-vertex path."""
    for u, v in product(range(1, 8), range(1, 16)):
        edges = [(0, 1), (0, 2)]
        for j, mask in [(3, u), (4, v)]:
            edges.extend((i, j) for i in range(j) if mask >> i & 1)
        yield graph(5, edges)


def test_five(a, p):
    d = block(p)
    den, W, h = outer(p)

    def extend(indices, previous):
        i = len(indices)
        if i == 5:
            raise AssertionError((a, p, indices))
        for x, row in enumerate(W):
            # Put equal-sized groups in lexicographic order of attachment columns.
            if any(
                p[-j - 1] == p[-j - 2]
                and (x >> j) & 3 == 1
                and all((z >> j) & 3 in (0, 3) for z in indices)
                for j in range(len(p) - 1)
            ):
                continue
            v = [den * a[i][j] - row[z] for j, z in enumerate(indices)]
            g = [r + [val] for r, val in zip(previous, v)] + [v + [11 * den - row[x]]]
            if d * det(g) * h ** (4 - i) > TARGET * den**5:
                extend((*indices, x), g)

    if d * h**5 > TARGET * den**5:
        extend((), [])


def components(n):
    yield list(combinations(range(n), 2))
    if n == 3:
        yield [(0, 1), (0, 2)]
    if n == 4:
        for i in (1, 2, 3, 6, 7):
            yield [(0, 1), (0, 2)] + [(j, 3) for j in range(3) if i >> j & 1]


def rank(matrix):
    rows = [[Q(v) for v in r] for r in matrix]
    k = 0
    for j in range(len(rows)):
        for i in range(k, len(rows)):
            if rows[i][j]:
                rows[k], rows[i] = rows[i], rows[k]
                u = rows[k]
                for i in range(k + 1, len(rows)):
                    if rows[i][j]:
                        z = rows[i][j] / u[j]
                        rows[i] = [x - z * y for x, y in zip(rows[i], u)]
                k += 1
                break
    return k


def check():
    bounds()
    for a in connected_five():
        for p in parts(6):
            test_five(a, p)
    high = {}
    for p in parts(11):
        for pieces in product(*(components(h) for h in p)):
            edges = [(i + sum(p[:l]), j + sum(p[:l])) for l, v in enumerate(pieces) for i, j in v]
            g = graph(11, edges)
            d = det(g)
            if d <= TARGET or isqrt(d) ** 2 != d:
                continue
            dims = [
                11 - rank([[x - t * int(i == j) for j, x in enumerate(r)] for i, r in enumerate(g)])
                for t in (8, 12)
            ]
            assert any(r % 2 for r in dims)
            assert len(edges) not in high
            high[len(edges)] = isqrt(d), p, dims
    assert set(high) == {4, 6, 8, 10}
    for t, v in sorted(high.items()):
        print(t, v)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
