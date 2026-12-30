"""Integer checks for the triple-root reduction in dimension eleven.

Run with four.py and the supplied certificates in the same folder.
"""

import json, lzma, sys
from pathlib import Path
import functools as ft
from collections import Counter as C
from itertools import product, permutations, combinations_with_replacement

sys.path.insert(0, str(Path(__file__).resolve().parent))
import four
from four import check


def build(split):
    k = 2

    mask = (1 << k) - 1
    w = 3 << k
    p = list(range(w))
    r = w + 1
    T, M, U, V = range(14, 18)
    Y, N = 18, 19
    extra = [T, M, U, V] + ([Y, N] if split else [])
    allv = p + [w, r] + extra
    I = -1
    G = []
    for pp in permutations(range(3)):
        for pm in permutations(range(k)):
            G.append(
                [
                    pp[x >> k] * (mask + 1)
                    + sum(1 << pm[j] for j in range(k) if (x >> j) & 1)
                    for x in p
                ]
                + [w, r]
                + (
                    extra
                    if pm[0] == 0
                    else extra[:2] + extra[2:4][::-1] + ([N, Y] if split else [])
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
    # O omitted, D double, L single among retained neighbours.
    # W (code 12) is the original root, R (13) the common direction.
    O = [x for x in p if (x & mask) == 0]
    D = [x for x in p if (x & mask) == mask]
    L = [x for x in p if (x & mask) in (1, 2)]
    ops.append(((4, I),) + tuple((-2, x) for x in O) + tuple((-1, x) for x in L))
    ops.append(((2, I),) + tuple((-1, x) for x in O))
    A = [[x for x in p if (x & mask) == u] for u in [1, 2]]
    for grp in A:
        ops.append(tuple((1, x) for x in grp) + ((-1, r),))
    ops.append(((1, I), (-1, r)) + tuple((-1, x) for x in D))
    ops.append(((1, r), (-1, w)) + tuple((1, x) for x in D))
    # T (14) is the triple group called P in the proof.
    # M,U,V (15,16,17) are M,C,E respectively.
    if split:

        ops.append(((1, T), (-1, w)))
        ops.append(((1, I), (-1, T), (-1, M), (-1, Y), (-1, N)))
        for grp, x in zip(A, (U, V)):
            ops.append(((1, I), (-1, x), (-1, x + 2)) + tuple((-1, z) for z in D + grp))
        Oglobal = ((2, Y), (2, N), (2, T), (1, M), (1, U), (1, V), (-1, I)) + tuple(
            (1, z) for z in D
        )
        ops.append(Oglobal + tuple((-1, x) for x in O))
        ops.append(((3, I), (-3, T), (-2, M), (-1, U), (-1, V), (-2, Y), (-2, N)))
        ops.append(
            ((3, I), (1, T), (1, Y), (1, N))
            + tuple((-2, x) for x in O)
            + tuple((-1, x) for x in L)
        )
    else:

        ops.append(((1, T), (-1, w)))
        ops.append(((1, I), (-1, T), (-1, M)))
        for grp, x in zip(A, (U, V)):
            ops.append(((1, I), (-1, x)) + tuple((-1, z) for z in D + grp))
        Oglobal = ((2, T), (1, M), (1, U), (1, V), (-1, I)) + tuple((1, z) for z in D)
        ops.append(Oglobal + tuple((-1, x) for x in O))
        ops.append(((3, I), (-3, T), (-2, M)))

    def norm(s):
        return min(s[i:] + s[:i] for i in range(len(s))) if s else s

    def act(s, a):
        return norm(tuple(a[x] if x >= 0 else x for x in s))

    def oa(q, a):
        return tuple(sorted((c, a[x] if x >= 0 else x) for c, x in q))

    keys = {}
    cache = {}

    def compatible(i, j):
        if i > j:
            i, j = j, i
        if i == j:
            return True
        if j >= Y:
            return i not in D + A[j - Y] and i not in (T, M, Y, w, r, j - 2)
        if j >= 14:
            if j == T:
                return True
            if j == M:
                return i not in (T, w)
            if i in (T, w, r) or i in D:
                return False
            return i not in A[j - U]
        if i == w or j == w:
            return True
        if j == r:
            return i not in D
        return (i >> k) != (j >> k) and not i & j & mask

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
        if split and len(t) == 3 and set(t) == {M, U, V}:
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
    for i, j in product([I] + allv, repeat=2):
        f = mon(w, i, j)
        f.subtract(mon(w, T, i, j))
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
    part = C()
    for i in p:
        total.update(mon(i))
        if i & mask:
            rank.update(mon(i))
            if (i >> k) == 0:
                part.update(mon(i))
        if i & mask == mask:
            joint.update(mon(i))
    return blocks, linear, ineq, mon, keys, identity, dims, rank, joint, total, part


def scale(w):
    def q(coef, *args):
        s = C({k: coef * v for k, v in w.items()})
        for x, a in zip(args[::2], args[1::2]):
            s.update({k: v * a for k, v in x.items()})
        return s

    return q


def common():
    B, L, H, keys, w, dims, rank, joint, total = four.build(False)
    q = scale(w)
    home = C({keys[(14,)]: 2})
    H = H + [q(11, dims, -1), q(-4, joint, 1), q(-12, rank, 1), q(3, home, -1)]
    yield "c4u12h3", (B, L, H, len(keys), next(iter(w)))


def tests(split):
    B, L, H, mon, keys, w, dims, rank, joint, total, part = build(split)
    q = scale(w)
    P = mon(14)
    M = mon(15)
    CE = q(0, mon(16), 2)
    PQ = q(0, mon(3, 14), 3)
    Z = mon(15, 16, 17)
    h = q(0, mon(3, 12), 3)
    b = q(0, mon(0, 13), 3)
    o = q(0, mon(0), 3)
    O = [(2, 14), (1, 15), (1, 16), (1, 17), (-1, -1)] + [(1, t) for t in (3, 7, 11)]
    if split:
        M = q(0, mon(15), 1, mon(18), 2)
        Z = q(0, mon(18, 17), 2)
        O = [(2, 18), (2, 19)] + O
    K = q(0, PQ, 1, Z, 1)
    miss = O + [(-1, t) for t in (0, 4, 8)]

    def tr(op, k):
        f = C()
        for a in product(op, repeat=k):
            coef = 1
            for x, y in a:
                coef *= x
            f.update({v: coef * n for v, n in mon(*[y for x, y in a]).items()})
        return f

    F = q(0, tr(O, 2), 1, tr(O, 1), -1)
    G = q(0, tr(O, 3), 1, tr(O, 1), -1)
    J = q(0, tr(miss, 2), 1, tr(miss, 1), -1)

    def system(ee, ii):
        return B, L + ee, H + [q(11, dims, -1)] + ii, len(keys), next(iter(w))

    def basis(c):
        eq = [q(0, G, 1, K, -6), q(-c, joint, 1), q(-11, dims, 1)] + (
            [q(-12, rank, 1)] if c != 3 else []
        )
        base = [
            q(0, P, c, PQ, -9),
            q(0, K, 3, F, -1),
            J,
            q(-7, o, 1),
            q(10, P, -1, M, -1),
            q(193 * ((10 - c) // 2), b, -1000),
            q(12, rank, -1),
            q(-11, rank, 1),
        ]
        return eq, base

    if not split:
        yield "mc2", system(*basis(2))
        eq, base = basis(3)
        p = 2
        yield "mp2", system(
            eq + [q(-p, P, 1)],
            base + [q(0, PQ, 1, Z, -1), q(-4, CE, 1), q(0, PQ, 1, h, -p)],
        )
        return
    eq, base = basis(3)
    Y = q(0, mon(18), 2)
    base += [
        q(4, P, -1),
        q(4, Y, -1),
        q(-1, Y, 1),
        q(-3, CE, 1),
        q(0, Z, 4, Y, -1),
        q(0, PQ, 4, P, -1),
        q(0, PQ, 1, h, -1),
        q(0, Y, 1, Z, -3),
    ]
    yield "sy1", system(eq + [q(-1, Y, 1)], base)
    p, y = 1, 2
    ee = eq + [q(-p, P, 1), q(-y, Y, 1), q(-6, CE, 1), q(-11, rank, 1)]
    ii = base + [q(0, PQ, 1, h, -p), q(6, CE, -1)]
    yield "z12", system(ee, ii)
    p, y = 2, 4
    yield "small24", system(
        eq + [q(-p, P, 1), q(-y, Y, 1)], base + [q(0, PQ, 1, h, -p), q(6, CE, -1)]
    )
    p, y = 2, 3
    for z, rk in [(3, 11), (3, 12)]:
        ee = eq + [q(-p, P, 1), q(-y, Y, 1), q(-z, CE, 1), q(-rk, rank, 1)]
        ii = base + [q(0, PQ, 1, h, -p), q(-7, h, 27), q(0, PQ, 3, Z, -1)]
        yield f"w{z}{rk}", system(ee, ii)


def cases():
    yield from common()
    yield from tests(False)
    yield from tests(True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for name, inputs in cases():
        with lzma.open(Path(__file__).with_name(name + ".xz"), "rt") as f:
            a, b = check(inputs, json.load(f))
            assert a + 11 * b < 0
            print(name, a, b, a + 11 * b, flush=True)
