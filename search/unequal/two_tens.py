"""Exclude a four-cycle with a degree-three event between nearly uniform tens."""

from collections import Counter
from functools import lru_cache
import gzip
from itertools import combinations, combinations_with_replacement, permutations
import json
from pathlib import Path
import sys
import lowsquare
from partial_dual import verify
from flat_holes import D

FILE = Path(__file__).with_suffix(".json.gz")


def possible(y):
    # all remaining have 0..4 contacts determined by 4-bit mask, no other root incidence.
    Y = y[:5]
    sizes = [4 - sum(bool(m >> i & 1) for m in Y) for i in range(2, 6)]
    for T in combinations_with_replacement(range(16), 5):
        d = (3, 4) + tuple(4 - a + sum(m >> i & 1 for m in T) for i, a in enumerate(sizes))
        if min(d) < 3 or max(d) > 4:
            continue
        Z = Y + tuple(m << 2 for m in T)
        N = [sum(1 << j for j, m in enumerate(Z) if m >> i & 1) for i in range(6)]
        M = {(i, j): (N[i] & N[j]).bit_count() for i, j in combinations(range(6), 2)}
        if any(
            m > 2 or (m == 0 and d[i] == d[j] == 4) or (m == 2 and d[i] == d[j] == 3)
            for (i, j), m in M.items()
        ):
            continue
        if any(
            d[t] == 3 and sum(t in pair and k == 2 for pair, k in M.items()) > 1 for t in range(6)
        ):
            continue
        if any((i & j).bit_count() > 2 for i, j in combinations(Z, 2)):
            continue
        yield T


def smallmask(c):
    return tuple(
        m for i in [1, 2] for m, n in enumerate(c) for _ in range(n) if m & i and m not in (7, 27)
    )


def mark(y, c, T):
    X = [7, 27] + list(smallmask(c)) + [m for m, n in enumerate(c) for _ in range(n) if not m & 3]
    for i, m in enumerate(T):
        for j in range(4):
            X[j + 2] |= (m >> j & 1) << (i + 5)
    Y = list(y) + [m << 2 for m in T]
    for i in range(5):
        for j in range(6, 10):
            Y[i] |= (X[j] >> i & 1) << j
    return X, Y


def trans(q):
    return [sum((m >> i & 1) << j for j, m in enumerate(q)) for i in range(10)]


@lru_cache(None)
def valid(y):
    return tuple(possible(y))


def orbits(c):
    g = smallmask(c)
    return [
        p
        for p in permutations(range(4))
        if tuple(g[j] for j in p) == g and (p[0] // 2 == p[1] // 2) and (p[2] // 2 == p[3] // 2)
    ]


def reps(y, c):
    aut = orbits(c)
    for t in valid(y):

        def pp(p, m):
            return sum(((m >> j) & 1) << i for i, j in enumerate(p))

        if any(tuple(sorted(pp(p, m) for m in t)) < t for p in aut):
            continue
        yield t


def pair(a, b):
    m = (a & b).bit_count()
    return m <= 2 and not (
        m == 0
        and a.bit_count() == b.bit_count() == 4
        or m == 2
        and a.bit_count() == b.bit_count() == 3
    )


def make(X, Y):
    def side(F, k, l):
        A = [[m] for m in F[:k]]
        for m in F[k:]:
            A.append(
                [
                    z
                    for t in range(1 << (10 - l))
                    if (z := m + (t << l)).bit_count() in (3, 4) and all(pair(z, h) for h in F[:k])
                ]
            )
        return A

    return side(X, 6, 5), side(Y, 5, 6)


def agrees(a, i, b, j):
    return (a >> j & 1) == (b >> i & 1)


def trim(A, B):
    while True:
        changed = False
        for U, V in ((A, B), (B, A)):
            for i, F in enumerate(U):

                def ok(m):
                    low = m.bit_count() == 3
                    if any(not any(agrees(m, i, u, j) for u in g) for j, g in enumerate(V)):
                        return False
                    # low with 2 repeated pairs, or low corner opposite low
                    fixed = 0
                    for j, g in enumerate(U):
                        if i == j:
                            continue
                        best = 2
                        for u in g:
                            if not pair(m, u):
                                continue
                            k = m & u
                            d = int(k.bit_count() == 2)
                            if (
                                d
                                and (low or u.bit_count() == 3)
                                and any(
                                    all(z.bit_count() == 3 for z in V[h])
                                    for h in range(10)
                                    if k >> h & 1
                                )
                            ):
                                continue
                            best = min(best, d)
                            if not best:
                                break
                        if best == 2:
                            return False
                        fixed += best
                    return fixed <= 1 or not low

                U[i] = [m for m in F if ok(m)]
                if not U[i]:
                    return
                changed |= len(U[i]) != len(F)
        if not changed:
            break
    return A, B


def stages(y, c):
    for t in reps(y, c):
        X, Y = mark(y, c, t)
        assert trans(X) == Y
        R = trim(*make(X, Y))
        if R:
            yield t, R


def branch(A, B):
    s, r, k = min(
        (len(q), r, k) for r, V in enumerate([A, B]) for k, q in enumerate(V) if len(q) > 1
    )
    for m in (A, B)[r][k]:
        P, Q = A.copy(), B.copy()
        (P, Q)[r][k] = [m]
        Z = trim(P, Q)
        if Z:
            yield Z


def matrices(A):
    return [
        [{i for i in range(10) if test(x >> i & 1 for x in M)} for M in A] for test in (all, any)
    ]


def visit(A, B, stats, data, create, depth=0):
    required, possible_rows = matrices(A)
    if create:
        from partial_dual import propose

        w = propose(required, possible_rows)
        try:
            verify(required, possible_rows, w, D)
        except ValueError:
            w = None
        data.append(w)
    else:
        w = next(data)
    if w is not None:
        verify(required, possible_rows, w, D)
        stats["certified", depth] += 1
        return
    if not any(len(q) > 1 for q in A + B):
        raise ValueError("unexcluded support")
    stats["split", depth] += 1
    for P, Q in branch(A, B):
        visit(P, Q, stats, data, create, depth + 1)


def inputs():
    cases = lowsquare.run()
    assert len(cases) == 24
    for c in cases:
        x = (7, 27) + smallmask(c)
        assert len(x) == 6
        y = tuple(sum(1 << j for j, m in enumerate(x) if m >> i & 1) for i in range(5))
        assert y[:2] == (15, 51)
        yield y, c


def run(create=False):
    if not __debug__ or D != 50000:
        raise ValueError("use ordinary assertions at 1/50000")
    data = [] if create else iter(json.loads(gzip.decompress(FILE.read_bytes())))
    stats = Counter()
    for i, (y, c) in enumerate(inputs()):
        stats["alignments"] += sum(1 for _ in reps(y, c))
        for t, (A, B) in stages(y, c):
            stats["retained"] += 1
            visit(A, B, stats, data, create)
    if create:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))
    else:
        assert not list(data)
    print(dict(stats))


if __name__ == "__main__":
    run("--generate" in sys.argv)
