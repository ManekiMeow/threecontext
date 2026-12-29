"""Restrictions on four-cycles between nearly flat tens."""

import gzip
import json
import sys
from itertools import product, combinations
from pathlib import Path
from flat_holes import cells, interval
from local import verdict
from unequal import total, Bank, Form

FILE = Path(__file__).with_suffix(".json.gz")


def options():
    # y1,y2 both meet x,z. y3 meets only x, y4,y5 only z, on these two.
    # intersections size>=2 in the remaining rows
    O = [
        m
        for m in range(32)
        if m.bit_count() > 1 and (m & 7).bit_count() <= 1 and (m & 27).bit_count() <= 2
    ]
    perms = [(a, 1 - a, 2, b, 7 - b) for a, b in product([0, 1], [3, 4])]
    P = [{m: sum(1 << q[i] for i in range(5) if m >> i & 1) for m in O} for q in perms]

    def grow(S, n, mult):
        if n == len(O):
            if any(tuple(sorted(g[z] for z in S)) < S for g in P):
                return
            for d in product((3, 4), repeat=5):
                if d[0] == d[1] == 3:
                    continue
                if any(
                    tuple(d[i] for i in q) < d and tuple(sorted(g[z] for z in S)) == S
                    for q, g in zip(perms, P)
                ):
                    continue
                if any(
                    (u == 0 and d[i] == d[j] == 4) or (u == 2 and d[i] == d[j] == 3)
                    for (i, j), u in mult.items()
                ):
                    continue
                if any(
                    d[t] == 3 and sum(t in pair and k == 2 for pair, k in mult.items()) > 1
                    for t in range(5)
                ):
                    continue
                a = [d[i] - (2 if i < 2 else 1) - sum(m >> i & 1 for m in S) for i in range(5)]
                if min(a) < 0 or sum(a) + len(S) > 8:
                    continue
                c = [0] * 32
                c[7] = c[27] = 1
                for z in S:
                    c[z] += 1
                for i, v in enumerate(a):
                    c[1 << i] = v
                c[0] = 10 - sum(c)
                yield tuple(c), d
            return
        m = O[n]
        for k in range(3):
            F = {pair: v + k * int(all(m >> t & 1 for t in pair)) for pair, v in mult.items()}
            if max(F.values()) > 2:
                break
            yield from grow(S + (m,) * k, n + 1, F)

    yield from grow(
        (),
        0,
        {
            (i, j): int(i < 3 and j < 3) + int(i != 2 and j != 2)
            for i, j in combinations(range(5), 2)
        },
    )


def build(x, y, c, d):
    L = [(s, m, 1) for s, v in enumerate([x, y]) for m in v] + [
        (s, m, n) for s, v in enumerate([c, d]) for m, n in enumerate(v) if n and not m & 3
    ]
    assert sum(i[2] for i in L) == 20

    def contact(i, j):
        if L[i][0] == L[j][0]:
            return False
        i, j = sorted((i, j))
        if i >= len(x) + len(y):
            return None
        return bool(L[j][1] & (1 << (i if i < len(x) else i - len(x))))

    return L, contact


def split(L, contact, count=10):
    s = Bank((10, 10, 11))
    r = s.one
    z = Form()
    C = range(len(L))
    by = [[i for i in C if L[i][0] == side] for side in (0, 1)]
    p = [s.var("p", i) for i in C]
    for i in C:
        interval(s, p[i], L[i][2])
    for J in by:
        s.eq.append(total(p[i] for i in J) - 10 * r)
    sets = set()
    for mask in range(1 << count):
        B = [i for i in range(count) if mask >> i & 1]
        if any(contact(i, j) for i, j in combinations(B, 2)):
            continue
        L1 = frozenset(B + [i for i in C if i >= count and not any(contact(i, j) for j in B)])
        if any(L1 <= t for t in sets):
            continue
        sets = {t for t in sets if not t <= L1} | {L1}
    S = [[Form() for j in C] for i in C]
    for k, U in enumerate(sorted(tuple(sorted(t)) for t in sets)):

        def G(i, j):
            return s.var(k, min(i, j), max(i, j))

        s.blocks.append([[G(i, j) for j in U[:-1]] for i in U[:-1]])
        for i, j in product(U[:-1], repeat=2):
            q = G(i, j)
            S[i][j].add(q)
            S[U[-1]][j].add(q, -1 if L[i][0] == L[U[-1]][0] else 1)
            S[i][U[-1]].add(q, -1 if L[j][0] == L[U[-1]][0] else 1)
            S[U[-1]][U[-1]].add(q, 1 if L[i][0] == L[j][0] else -1)
    for i in C:
        s.eq.append(total(S[i][j] for j in by[0]) - p[i])

    def X(i, j):
        if i == j:
            return p[i]
        if contact(i, j) is False:
            return z
        return s.var("x", min(i, j), max(i, j))

    for i in C:
        s.eq.append(total(X(i, j) for j in by[1 - L[i][0]]) - p[i])
    V = by[0][:-1] + by[1][:-1]
    s.blocks.append([[X(i, j) - S[i][j] for j in V] for i in V])
    s.dedup()
    return s


def half(c):
    s = cells(c)
    for m in (7, 27):
        assert c[m] == 1
        s.eq.append(
            s.var("p", (1, m))
            - total(s.var("k", (0, 1 << i), (1, m)) for i in range(5) if m >> i & 1)
        )
    return s


def norm(c, d):
    if d[0] == 4 and d[1] == 3:
        return tuple(c[(i & 28) | ((i & 1) << 1) | ((i & 2) >> 1)] for i in range(32))
    return c


def close(S, create, D):
    if create:
        from generate import solve, round_dual

        z = solve(
            S, options={"direct_solve_method": "faer", "static_regularization_constant": 1e-6}
        )
        D.append(round_dual(S, z) if z.z[0] < -1e-8 else None)
        if D[-1] is not None and not verdict(S, D[-1]):
            D[-1] = None
        return D[-1] is not None
    val = next(D)
    if val is None:
        return False
    if not verdict(S, val):
        raise ValueError("invalid dual")
    return True


def run(create=False):
    if not __debug__:
        raise ValueError("enable assertions")
    D = [] if create else iter(json.loads(gzip.decompress(FILE.read_bytes())))
    keep = []
    for i, (c, d) in enumerate(options()):
        if not close(half(c), create, D):
            keep.append((norm(c, d), d))
    print(i + 1, len(keep), flush=True)
    assert i + 1 == 222 and len(keep) == 30
    pairs = 0
    for u, (c, h) in enumerate(keep):
        if min(h[:2]) != 3:
            continue
        for d, k in keep[u:]:
            if min(k[:2]) != 3:
                continue
            X = [m for m, n in enumerate(c) for _ in range(n) if m & 3 and m not in (7, 27)]
            Y = [m for m, n in enumerate(d) for _ in range(n) if m & 3 and m not in (7, 27)]
            assert X in ([1, 2, 2], [1, 2, 10]) and Y in ([1, 2, 2], [1, 2, 10])
            if X != Y:
                continue
            x = (7, 27, 1, X[-1], 2)
            assert all(
                (a >> j & 1) == (b >> i & 1) for i, a in enumerate(x) for j, b in enumerate(x)
            )
            s = split(*build(x, x, c, d))
            if not close(s, create, D):
                raise ValueError("joint", c, d)
            pairs += 1
    print(pairs)
    assert pairs == 13
    if create:
        FILE.write_bytes(gzip.compress(json.dumps(D, separators=(",", ":")).encode(), mtime=0))
    else:
        assert not list(D)
    return [c for c, d in keep if min(d[:2]) == 4]


if __name__ == "__main__":
    run("--generate" in sys.argv)
