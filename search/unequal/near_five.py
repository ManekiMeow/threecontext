"""Exclude degree five between nearly uniform tens, arbitrary third size."""

import gzip
import json
import sys
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path
from flat_holes import D, marks, square, cells
from lowsquare import split, close

FILE = Path(__file__).with_suffix(".json.gz")


def local():
    for e in (3, 4, 5):
        for m in range(e):
            if e <= 4 and m in (1, 2):
                continue
            yield "pair", marks((5 - e + m, 5 - m, e - m, m))
    for e in (3, 4):
        yield "two threes", square(e, 5)
    for inside in [0, 1]:
        yield "disjoint", opposite(inside)
    for e, m in [(4, 1), (3, 2)]:
        c = (5 - e + m, 5 - m, e - m, m)
        for a, b in [(3, 1), (3, 2), (4, 1), (4, 2)]:
            if e == 3 and (a, b) in [(3, 1), (4, 1)]:
                continue
            for s, t in product(range(m + 1), range(e - m + 1)):
                z = (a - b - t, b - s, t, s)
                if (
                    min(z) < 0
                    or any(i > j for i, j in zip(z, c))
                    or s + t > 2
                    or (a == e == 3 and s + t == 2)
                    or (a == e == 4 and not s + t)
                ):
                    continue
                if e == 4 and s == 0:
                    continue
                if e == 3 and a == 4 and s + t == 1:
                    continue
                yield "third at " + str(e), cells(tuple(j - i for i, j in zip(z, c)) + z)
    for a, b, d in product([3, 4, 5], repeat=3):
        if a > b or a + b + d > 13 or [a, b, d].count(5) > 1 or (a, b, d) == (4, 4, 3):
            continue
        yield "neighbors", case(a, b, d)


def opposite(inside):
    L = [
        (0, 0, 1),
        (1, 0, 1),
        (1, 0, 1),
        (1, 0, 5 - inside),
        (1, 0, 3 + inside),
        (0, 1, 4 - inside),
        (0, 2, 4),
        (0, 0, 1 + inside),
    ]

    def contact(i, j):
        i, j = sorted((i, j))
        if L[i][0] == L[j][0]:
            return False
        if i == 0:
            return j == 3 or (j == 1 and bool(inside))
        if i <= 2:
            return i == L[j][1]
        return None

    return split(L, contact, 3)


def case(a, b, d):
    L = [
        (0, 0, 1),
        (0, 0, 1),
        (1, 0, 1),
        (1, 0, 1),
        (1, 0, 1),
        (1, 0, 3),
        (1, 0, 4),
        (0, 2, a - 2),
        (0, 3, b - 2),
        (0, 4, d - 1),
    ]
    n = 8 - (a - 2) - (b - 2) - (d - 1)
    if n:
        L.append((0, 10, n))

    def contact(i, j):
        i, j = sorted((i, j))
        if L[i][0] == L[j][0]:
            return False
        if i == 0:
            return j in (2, 3, 5)
        if i == 1:
            return j in (2, 3, 4)
        if i in (5, 6):
            return None
        return i == L[j][1]

    return split(L, contact, 5)


def uopt():
    pairs = [(1 << i) + (1 << j) for i, j in combinations(range(5), 2)]
    for h in range(1, 10):
        for edges in combinations(pairs, h):
            for d in combinations_with_replacement([3, 4, 5], 5):
                if d.count(5) > 1 or sum(d) != 14 + h:
                    continue
                c = [0] * 32
                c[31] = 1
                for z in edges:
                    c[z] = 1
                if d[-1] == 5 and any(d[j] == 4 and (16 | 1 << j) not in edges for j in range(4)):
                    continue
                for i, a in enumerate(d):
                    c[1 << i] = a - 1 - sum(z >> i & 1 for z in edges)
                if min(c) < 0:
                    continue
                if any(
                    tuple(
                        sorted(
                            (1 << p[j]) + (1 << p[k])
                            for j, k in combinations(range(5), 2)
                            if c[(1 << j) + (1 << k)]
                        )
                    )
                    < tuple(sorted(edges))
                    for p in permutations(range(5))
                    if tuple(d[j] for j in p) == d
                ):
                    continue
                yield tuple(c), d


def ucol(c):
    L = (
        [(0, 0, 1)]
        + [(1, 1 << j, 1) for j in range(5)]
        + [(1, 0, 5)]
        + [(0, m, n) for m, n in enumerate(c) if m and m != 31 and n]
    )

    def contact(i, j):
        i, j = sorted((i, j))
        if L[i][0] == L[j][0]:
            return False
        if not i:
            return j != 6
        if i == 6:
            return None
        return bool(L[i][1] & L[j][1])

    return split(L, contact, 6)


def center(c, z, H):
    masks = list(m for m, n in enumerate(c) for _ in range(n))
    mask = [m + (32 if i in H or m == z else 0) for i, m in enumerate(masks)]
    L = (
        [(1, 1 << j, 1) for j in range(6)]
        + [(0, 31, 1), (0, z + 32, 1), (1, 0, 4)]
        + [(0, m, n) for m, n in sorted(Counter(mask).items()) if m not in (31, z + 32)]
    )

    def contact(i, j):
        i, j = sorted((i, j))
        if L[i][0] == L[j][0]:
            return False
        if i == 8:
            return None
        if j == 8:
            return False
        return bool(L[i][1] & L[j][1])

    return split(L, contact, 6)


def cases(c, d):
    masks = list(m for m, n in enumerate(c) for _ in range(n))
    for z in sorted(
        set(
            m
            for m in masks
            if m.bit_count() == 2 and all(d[j] == 4 for j in range(5) if m >> j & 1)
        )
    ):
        for H in combinations([i for i, m in enumerate(masks) if not m & z], 2):
            if any(m.bit_count() == 2 and not m & z and i not in H for i, m in enumerate(masks)):
                continue
            yield z, H


def w2():
    pairs = [(1 << i) + (1 << j) for i, j in combinations(range(5), 2)]
    for T in combinations_with_replacement(pairs, 9):
        if any(T.count(p) > 2 for p in T):
            continue
        d = tuple(sum(t >> i & 1 for t in T) for i in range(5))
        if d not in [(3, 3, 4, 4, 4), (3, 3, 3, 4, 5)]:
            continue
        if any(
            T.count(2**i + 2**j) == 0 and d[i] >= 4 and d[j] >= 4
            for i, j in combinations(range(5), 2)
        ):
            continue
        if d[-1] == 5 and any(T.count(2**j + 16) != d[j] - 2 for j in range(4)):
            continue
        c = (1,) + tuple(T.count(m) for m in range(1, 32))
        if any(
            tuple(c[sum(1 << p[j] for j in range(5) if m >> j & 1)] for m in range(32)) < c
            for p in permutations(range(5))
            if tuple(d[i] for i in p) == d
        ):
            continue
        yield c


def canonical(c):
    F = tuple(t for t, m in enumerate(c) for _ in range(m) if t)
    d = tuple(sum(t >> i & 1 for t in F) for i in range(5))
    aut = [
        {m: sum(1 << p[j] for j in range(5) if m >> j & 1) for m in F}
        for p in permutations(range(5))
        if tuple(d[i] for i in p) == d
        and tuple(sorted(sum(1 << p[j] for j in range(5) if m >> j & 1) for m in F)) == F
    ]
    for k in (3, 4, 5):
        if k == 5 == d[-1]:
            continue
        for H in sorted(set(combinations(F, k - 1))):
            if any(tuple(sorted(g[z] for z in H)) < H for g in aut):
                continue
            u = [sum(m >> j & 1 for m in H) for j in range(5)]
            if max(u) > 2 or any(d[j] >= 4 and k >= 4 and not u[j] for j in range(5)):
                continue
            if any(
                (d[j] == 5 and u[j] != k - 2) or (k == 5 and u[j] != d[j] - 2) for j in range(5)
            ):
                continue
            yield H


def opposition(q, k):
    # q describes nine further rows on the five W columns and k marked U columns.
    assert len(q) == 9
    n = 6 + k
    L = (
        [(0, 0, 1)]
        + [(1, 1 << j, 1) for j in range(5 + k)]
        + [(1, 0, 5 - k)]
        + [(0, m, h) for m, h in sorted(Counter(q).items())]
    )

    def contact(i, j):
        i, j = sorted((i, j))
        if L[i][0] == L[j][0]:
            return False
        if not i:
            return j >= 6
        if i == n:
            return None
        return bool(L[i][1] & L[j][1])

    return split(L, contact, n)


def transform(F):
    # All images under automorphisms of the multiset of pairs.
    for p in permutations(range(5)):
        g = tuple(sum(1 << p[j] for j in range(5) if m >> j & 1) for m in F)
        if tuple(sorted(g)) == F:
            yield g


def extend(F, aut, live):
    # Choose extra U columns. Every single extra column must still be possible.
    allowed = {tuple(sorted(g[F.index(z)] for z in h)) for h in live for g in aut}
    return sorted(
        S for a in (2, 3, 4) for S in combinations(range(9), a) if tuple(F[i] for i in S) in allowed
    )


def shape(aut, X):
    return min(
        tuple(sorted(g[i] + sum((32 << j) for j, k in enumerate(p) if i in X[k]) for i in range(9)))
        for g in aut
        for p in permutations(range(len(X)))
    )


def certify(test):
    for name, s in local():
        if not test(name, s):
            raise ValueError(name)
    for c, d in uopt():
        T = list(cases(c, d))
        if not T or test("U", ucol(c)):
            continue
        for z, H in T:
            if not test("sixth", center(c, z, H)):
                raise ValueError(c, z, H)
    for c in w2():
        F = tuple(t for t, m in enumerate(c) for _ in range(m) if t)
        if test("W", opposition(F, 0)):
            continue
        G = list(transform(F))
        live = []
        for H in canonical(c):
            used = Counter(H)
            q = [
                m + 32 * h
                for m, b in enumerate(c)
                if m and b
                for h, n in enumerate([b - used[m], used[m]])
                for _ in range(n)
            ]
            if not test("W+1", opposition(q, 1)):
                live.append(H)
        U = extend(F, G, live)
        P = {(x, y): shape(G, (x, y)) for x, y in combinations(U, 2) if len(set(x) & set(y)) <= 1}
        remaining = {q for q in sorted(set(P.values())) if not test("W+2", opposition(q, 2))}
        Z = {
            shape(G, T)
            for T in combinations(U, 3)
            if all(P.get(t) in remaining for t in combinations(T, 2))
            and not set.intersection(*map(set, T))
        }
        for q in sorted(Z):
            if not test("W+3", opposition(q, 3)):
                raise ValueError(q)


def run(create=False):
    if not __debug__ or D != 50000:
        raise ValueError("use ordinary assertions at 1/50000")
    data = [] if create else iter(json.loads(gzip.decompress(FILE.read_bytes())))
    stats = Counter()

    def test(name, s):
        done = close(s, create, data)
        stats[name, done] += 1
        return done

    certify(test)
    print(dict(stats))
    if create:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))
    else:
        assert not list(data)


if __name__ == "__main__":
    run("--generate" in sys.argv)
