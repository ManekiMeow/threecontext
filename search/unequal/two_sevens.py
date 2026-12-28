"""At most one row of degree seven or more between the tens at 31."""

import gzip
import json
import sys
from functools import reduce
from itertools import combinations, combinations_with_replacement, permutations, product
from operator import or_
from pathlib import Path

from rowcaps import Form, System, total, verify

FILE = Path(__file__).with_suffix(".json.gz")


def build(shape, edges):
    s = System()
    assert [sum(n for a, n in shape if a == i) for i in range(3)] == [10, 10, 11]
    for i in [0, 1]:
        s.pos.append(2 * s.one - 27 * s.var("p", i))

    def p(i):
        return s.var("p", i)

    def v(i, j):
        return s.var("b", *sorted((i, j)))

    def t(w, z):
        return s.var("t", *sorted((w, z)))

    def bare(i, j):
        if i == j:
            return p(i)
        if shape[i][0] == shape[j][0] or edges(i, j) is False:
            return Form()
        return v(i, j)

    def dot(w, z):
        i, h = w
        j, k = z
        a = shape[i][0]
        b = shape[j][0]
        if h == k:
            if a == h or b == k:
                return bare(i, j)
            if edges(i, j) is True:
                return Form()
            return t(w, z)
        if h == a:
            if k == b:
                return bare(i, j)
            return dot((i, k), z)
        if k == b:
            return dot(z, w)
        if i == j and shape[i][1] == 1:
            return Form()
        return t(w, z)

    L = [(i, h) for i in range(len(shape)) for h in range(3)]
    G = [[dot(u, v) for u in L] for v in L]
    s.blocks.append(G)
    by = [[i for i, (a, n) in enumerate(shape) if a == h] for h in range(3)]
    for a, jj in enumerate(by):
        s.eq.append(total(p(i) for i in jj) - s.one)
        for z in L:
            s.eq.append(total(dot((i, a), z) for i in jj) - p(z[0]))
        for i in jj:
            h, k = sorted({0, 1, 2} - {a})
            n = shape[i][1]
            s.pos.append(n * s.one - 9 * p(i))
            if n > 1:
                s.pos.append((n - 1) * p(i) - 8 * dot((i, h), (i, k)))
            s.pos.append(
                (sum(shape[j][1] for j in jj) - n - 9) * (s.one - p(i))
                + 8 * p(i)
                - 8 * dot((i, h), (i, k))
            )
    return s


def coarse():
    # a,b,neutral counts. x sees a+common, y sees b+common. u private C x, v private C y.
    for a, b, n in [(3, 3, 0), (2, 2, 1), (3, 2, 0)]:
        for t in range(n + 1):
            for u, v in product(range(1, b + n + 1 - t), range(1, a + n + 1 - t)):
                if u + v + t < 3 or u + v + t > a + b + n or a == b and u > v:
                    continue
                yield a, b, n, u, v, t


def get(a, b, n, u, v, t, X=None, Y=None):
    M = 10 - a - b - n
    W = [(1, 1)] * (a + b + n)
    S = [(0, 1), (0, 1), (0, 8)] + W + [(1, M)]
    col = len(S)
    C = []
    for tag, z, li in [(1, u, X), (2, v, Y), (3, t, None)]:
        if li is None:
            if z:
                C.append((tag, z, None))
        else:
            assert z == len(li)
            C.extend((tag, 1, i) for i in li)
    S += [(2, r) for _, r, m in C] + [(2, 11 - u - v - t)]

    def edges(i, j):
        if i > j:
            return edges(j, i)
        if S[i][0] == S[j][0] or i == 2 or j == len(S) - 1 and i >= 3:
            return None
        if i < 2:
            if j >= col:
                return bool(C[j - col][0] >> i & 1) if j + 1 < len(S) else False
            return j == col - 1 or (j - 3 < a if not i else a <= j - 3 < a + b)
        if i == col - 1:
            return False
        k, r, h = C[j - col]
        if k & 1 and i - 3 < a or k & 2 and a <= i - 3 < a + b:
            return False
        if k == 3:
            return True
        if h is None:
            return True if r == 1 and i - 3 < a + b else None
        l = i - 3 - a if k == 1 else min(a, i - 3)
        return bool(h >> l & 1)

    return build(S, edges)


def private(s, n, r):
    Z = range(1, 1 << (s + n))
    for C in combinations(Z, r):
        if reduce(or_, C) != (1 << (s + n)) - 1:
            continue
        if any(
            tuple(
                sorted(
                    sum((m >> j & 1) << i for i, j in enumerate((*p, *range(s, s + n)))) for m in C
                )
            )
            < C
            for p in permutations(range(s))
        ):
            continue
        yield C


def remaining(a, b, h):
    # order x,y,z,A-others; B=[first triple,second triple,U hits,U misses]; C=2 x,2 y,rest
    S = [(0, 1)] * 3 + [(0, 7)] + [(1, 1)] * 6
    U = 10
    if h:
        S.append((1, h))
    S.append((1, 4 - h))
    C = len(S)
    S += [(2, 1)] * 4 + [(2, 7)]

    def edge(i, j):
        if i > j:
            return edge(j, i)
        if S[i][0] == S[j][0] or i == 3:
            return None
        if i < 3 and j < C:
            if i == 0:
                return j < 7 or j >= U
            if i == 1:
                return j >= 7
            if j >= U:
                return bool(h and j == U)
            return bool((a + 8 * b) >> (j - 4) & 1)
        if j == C + 4:
            return False if i < 2 else None
        # first C pair sees x, second B triple. second C pair sees y, first B triple.
        k = j - C
        m = (3, 5)[k % 2]
        if i < 2:
            return i == k // 2
        if i == 2:
            return not bool((a if k >= 2 else b) & m)
        if i >= U:
            return False
        return bool(((m if k >= 2 else 8 * m) >> (i - 4)) & 1)

    s = build(S, edge)
    p = lambda i: s.var("p", i)
    s.pos.append(8 * p(2) + p(0) + p(1) - s.one)
    if a.bit_count() + b.bit_count() + h == 3:
        s.pos.append(71 * s.one - 640 * p(2))
    return s


SPLIT = {(3, 3, 0, 2, 2, 0), (3, 3, 0, 2, 3, 0), (2, 2, 1, 2, 2, 0)}


def models():
    for c in coarse():
        if c not in SPLIT:
            yield ("coarse", c), get(*c)
            continue
        a, b, n, u, v, t = c
        assert t == 0 and a == b
        for x, y in product(private(b, n, u), private(a, n, v)):
            if u == v and y < x:
                continue
            if n == 0 and x == y == (3, 5):
                for i, j in combinations_with_replacement([0, 1, 2, 3, 6, 7], 2):
                    for h in range(4):
                        if 3 <= h + i.bit_count() + j.bit_count() <= 4:
                            yield ("largest", i, j, h), remaining(i, j, h)
            else:
                yield ("split", c, x, y), get(*c, x, y)


def run(create=False):
    if not __debug__:
        raise ValueError("use ordinary assertions")
    if create:
        from generate import round_dual, solve

        data = []
    else:
        data = json.loads(gzip.decompress(FILE.read_bytes()))
    from collections import Counter

    counts = Counter()
    for i, (tag, s) in enumerate(models()):
        if create:
            print(i, tag, flush=True)
            z = solve(
                s, options={"static_regularization_constant": 1e-6, "direct_solve_method": "faer"}
            )
            if z.z[0] >= -1e-8:
                raise ValueError("no contradiction", tag, z.status)
            data.append(round_dual(s, z))
        verify(s, data[i])
        counts[tag[0]] += 1
    if i + 1 != len(data):
        raise ValueError("unused data")
    print(dict(counts))
    if create:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    run("--generate" in sys.argv)
