"""Integer certificates for four additional bases in dimension eleven.

Run python -I four.py. The optional generator needs cvxpy and Clarabel.
"""

import json
import lzma
from pathlib import Path
import functools as ft
from collections import Counter as C
from itertools import product, permutations, combinations_with_replacement


def build(asym):
    # The retained groups are numbered by 4 * cover + membership mask.
    # W, R = root and residual projections. U, V = unseen exclusives
    # in the root cover. N = unseen intersection (only symmetric run).
    k = 2
    mask = (1 << k) - 1
    w = 3 << k
    p = list(range(w))
    r = w + 1
    U, V, N = 14, 15, 16
    allv = list(range(16 if asym else 23))
    I = -1
    G = []
    for pp in permutations(range(3)):
        if asym and pp[0] != 0:
            continue
        for pm in permutations(range(k)):
            G.append(
                [
                    pp[x >> k] * (mask + 1)
                    + sum(1 << pm[j] for j in range(k) if (x >> j) & 1)
                    for x in p
                ]
                + [w, r]
                + ([U, V] if pm[0] == 0 else [V, U])
                + (
                    []
                    if asym
                    else [N]
                    + [17 + 2 * pp[i] + pm[j] for i in range(3) for j in range(2)]
                )
            )

    def lift(a):
        return ((1, a),)

    cliques = [list(range(i * (1 << k), (i + 1) * (1 << k))) for i in range(3)] + [
        [x for x in p if (x >> j) & 1] for j in range(k)
    ]
    ops = (
        [lift(I)]
        + list(map(lift, allv))
        + [lift(I) + tuple((-1, x) for x in q) for q in cliques]
        + [tuple((1, x) for x in q) + ((-1, w),) for q in cliques]
    )
    # Complementary groups D_12,D_34.
    O = [x for x in p if (x & mask) == 0]
    D = [x for x in p if (x & mask) == mask]
    A = [[x for x in p if (x & mask) == u] for u in [1, 2]]
    for grp in A:
        ops.append(tuple((1, x) for x in grp) + ((-1, r),))
    ops.append(((1, I), (-1, r)) + tuple((-1, x) for x in D))
    ops.append(((1, r), (-1, w)) + tuple((1, x) for x in D))

    if asym:
        for grp, x in zip(A, (U, V)):
            ops.append(((1, I), (-1, x)) + tuple((-1, z) for z in D + grp))
        ops.append(((1, I), (-1, U), (-1, V), (-1, w)))
        ops.append(
            ((1, I), (1, U), (1, V))
            + tuple((1, z) for z in D)
            + tuple((-1, x) for x in O)
        )
        ops.append(
            ((4, I),) + tuple((-2, x) for x in O) + tuple((-1, x) for x in A[0] + A[1])
        )
        ops.append(((2, I),) + tuple((-1, x) for x in O))

    else:
        for grp, x in zip(A, (U, V)):
            ops.append(((1, I), (-1, x), (-1, N)) + tuple((-1, z) for z in D + grp))
        ops.append(((1, I), (-1, U), (-1, V), (-1, w)))
        ops.append(((1, I), (-1, r), (-1, N)) + tuple((-1, x) for x in D))
        ops.append(
            ((2, I), (1, N), (-1, w))
            + tuple((1, z) for z in D)
            + tuple((-1, x) for x in O)
        )
        ops.append(
            ((1, I), (2, N), (1, U), (1, V))
            + tuple((1, z) for z in D)
            + tuple((-1, x) for x in O)
        )
        for i in range(3):
            ops.append(
                ((1, I), (-1, 17 + 2 * i), (-1, 18 + 2 * i))
                + tuple((-1, z) for z in cliques[i])
            )

    def norm(s):
        return min(s[i:] + s[:i] for i in range(len(s))) if s else s

    def act(s, a):
        return norm(tuple(a[x] if x >= 0 else x for x in s))

    def oa(q, a):
        return tuple(sorted((c, a[x] if x >= 0 else x) for c, x in q))

    keys = {}
    cache = {}

    def compatible(i, j):
        if i < 0 or j < 0:
            return True
        if i > j:
            i, j = j, i
        if i == j:
            return True
        if j >= 17:
            t = (j - 17) % 2
            col = (j - 17) // 2
            if i >= 17:
                return (i - 17) // 2 != col and (i - 17) % 2 != t
            if i in (w, r, N, 14 + t) or i in D + A[t]:
                return False
            return i not in cliques[col]
        if j >= 14:
            if j == N:
                return i in O
            return i not in (w, r, U) and i not in D + A[j - U]
        if w in (i, j):
            return True
        if r in (i, j):
            return i not in D and j not in D
        return (i >> k) != (j >> k) and not (i & j & mask)

    @ft.lru_cache(None)
    def E(v):
        t = []
        for x in v:
            if x != I and (not t or t[-1] != x):
                t.append(x)
        if len(t) > 1 and t[0] == t[-1]:
            t.pop()
        t = tuple(t)
        if t in cache:
            return cache[t]
        if any(not compatible(x, y) for x, y in zip(t, t[1:] + t[:1])):
            return None
        if len(t) == 3 and max(t) < w and (t[0] | t[1] | t[2]) & mask == mask:
            return None
        u = min(min(act(t, a), act(t[::-1], a)) for a in G)
        cache[t] = keys.setdefault(u, len(keys))
        return cache[t]

    def mon(*v):
        return C({E(v): 1}) if E(v) is not None else C()

    def entry(Q, R, i, j):
        u = C()
        for c, x in Q:
            for d, y in R:
                xy = E((x, i, y, j))
                if xy is not None:
                    u[xy] += c * d
        return u

    blocks = []
    linear = []
    ineq = []
    identity = mon(w)
    dims = mon()

    for q in cliques:
        for i, j in product([I] + allv, repeat=2):
            f = mon(w, i, j)
            for b in q:
                f.subtract(mon(w, b, i, j))
            linear.append(f)
    for i in p:
        if i & mask == mask:
            f = mon(i)
            f.subtract(C({E((w, i)): 9}))
            ineq.append(f)
    for i, j in product([I] + allv, repeat=2):
        f = C()
        for b in O:
            f.update(mon(w, b, i, j))
        for b in D:
            f.subtract(mon(w, b, i, j))
        f.subtract(mon(w, i, j))
        linear.append(f)
    f = mon(r)
    f.subtract(mon(w))
    linear.append(f)
    for i, j in product([I] + allv, repeat=2):
        f = mon(w, i, j)
        f.subtract(mon(w, r, i, j))
        for b in D:
            f.subtract(mon(w, b, i, j))
        linear.append(f)
        for q in A:
            f = mon(r, i, j)
            for b in q:
                f.subtract(mon(r, b, i, j))
            linear.append(f)

    if not asym:
        # Each full row resolves the identity. Multiply on one side by
        # all words up to length three and take the real part of the trace.
        for t in range(2):
            row = A[t] + D + [N, 14 + t] + [17 + 2 * i + t for i in range(3)]
            for i, j, z in product([I] + allv, repeat=3):
                if i == I and j != I:
                    continue
                if z != I and j == I:
                    continue
                if i == I and z != I:
                    continue
                if not compatible(i, j) or not compatible(j, z):
                    continue
                f = mon(i, j, z)
                for b in row:
                    f.subtract(mon(b, i, j, z))
                linear.append(f)
    seen = set()
    for qi, ri in combinations_with_replacement(range(len(ops)), 2):

        Q = ops[qi]
        R = ops[ri]
        key = min(tuple(sorted([oa(Q, a), oa(R, a)])) for a in G)
        if key in seen:
            continue
        seen.add(key)
        m = [i for i in [I] + allv if entry(Q, R, i, i)]
        cols = [entry(Q, R, i, j) for i in m for j in m]
        if cols:
            blocks.append((len(m), cols))
    # Nonnegative traces of products XYXZ for projections X,Y,Z.
    for x in list(keys):
        if len(x) == 4 and (x[0] == x[2] or x[1] == x[3]):
            ineq.append(mon(*x))

    def uni(rows):
        known = set()
        out = []
        for v in rows:
            r = {i: z for i, z in v.items() if z}
            key = tuple(sorted(r.items()))
            if key and key not in known:
                out.append(r)
                known.add(key)
        return out

    linear = uni(linear)
    ineq = uni(ineq)
    rank = C()
    joint = C()
    total = C()
    for i in p:
        total.update(mon(i))
        if i & mask:
            rank.update(mon(i))
        if i & mask == mask:
            joint.update(mon(i))
    return blocks, linear, ineq, keys, identity, dims, rank, joint, total


def check(inputs, certificate):
    B, L, H, n, w = inputs
    y, z, F = certificate
    assert len(y) == len(L) and len(z) == len(H) and len(F) == len(B)
    r = C()

    def add(c, f):
        assert type(c) is int
        for i, v in f.items():
            r[i] += v * c

    for c, f in zip(y, L):
        add(c, f)
    for c, f in zip(z, H):
        assert c >= 0
        add(c, f)
    for (m, A), M in zip(B, F):
        for v in M:
            assert len(v) == m and all(type(x) is int for x in v)
            for i, c in enumerate(v):
                for j, b in enumerate(v):
                    add(c * b, A[i * m + j])
    return r[w], sum(abs(c) for i, c in r.items() if i != w)


def cases(asym):
    B, L, H, keys, w, dims, rank, joint, total = build(asym)

    def row(coef, *args):
        f = C({i: coef * v for i, v in w.items()})
        for x, m in zip(args[::2], args[1::2]):
            f.update({i: m * v for i, v in x.items()})
        return f

    def system(*rows):
        return B, L, H + [row(11, dims, -1), *rows], len(keys), next(iter(w))

    o = row(0, total, 1, rank, -1)
    if not asym:
        home = C({keys[(14,)]: 2})
        yield "right", system(row(-5, joint, 1))
        yield "unionlow", system(row(10, rank, -1))
        yield "unionhigh", system(row(-13, rank, 1))
        yield "o6", system(row(6, o, -1))
        yield "c2hsmall", system(row(2, joint, -1), row(-12, rank, 1), row(3, home, -1))
        return
    E = [
        row(-11, rank, 1),
        row(12, rank, -1),
        row(4, joint, -1),
        row(-2, joint, 1),
        row(-7, o, 1),
    ]
    single = C({keys[(1,)]: 2})
    pair = C({keys[(4, 8)]: 1})
    yield "oo", system(*E, row(0, pair, -1))
    yield "s", system(*E, row(1, single, -1))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for asym in (False, True):
        for name, inputs in cases(asym):
            with lzma.open(Path(__file__).with_name(name + ".xz"), "rt") as f:
                certificate = json.load(f)
            a, r = check(inputs, certificate)
            print(name, a, r, a + 11 * r, flush=True)
            assert a + 11 * r < 0
