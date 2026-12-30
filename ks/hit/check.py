"""Integer trace certificates for one or two further bases through a root.

Each ordinary label is a cover number followed by k membership bits.
The extra label w is the root projection, I is the identity.
Run this file with Python 3 and assertions enabled.
"""

import json
import lzma
from pathlib import Path
import functools as ft
from collections import Counter as C
from itertools import product, permutations, combinations_with_replacement


@ft.lru_cache(None)
def build(k, asym=False):

    mask = (1 << k) - 1
    w = 3 << k
    p = list(range(w))
    allv = p + [w]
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
                + [w]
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

    def norm(s):
        return min(s[i:] + s[:i] for i in range(len(s))) if s else s

    def act(s, a):
        return norm(tuple(a[x] if x >= 0 else x for x in s))

    def oa(q, a):
        return tuple(sorted((c, a[x] if x >= 0 else x) for c, x in q))

    keys = {}
    cache = {}

    def compatible(i, j):
        return i == w or j == w or i == j or ((i >> k) != (j >> k) and not i & j & mask)

    @ft.lru_cache(None)
    def E(v):
        """Real cyclic trace of a word. Return None for a forced zero."""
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
        if len(t) == 3 and w not in t and (t[0] | t[1] | t[2]) & mask == mask:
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
    seen = set()
    # Gram blocks of two-sided paths, one per symmetry orbit.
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

    # Nonnegative traces of products PQPR of projections.
    for Q in ops:
        for R in ops:
            if Q > R:
                continue
            for P in ops:
                u = C()
                for c, x in P:
                    for d, y in P:
                        for o, z in entry(Q, R, x, y).items():
                            u[o] += c * d * z
                ineq.append(u)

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
    return blocks, linear, ineq, keys, identity, dims, rank, joint, total, part


def limits(k, asym, d, extra):
    blocks, lin, ineq, keys, identity, dims, rank, joint, total, part = build(k, asym)
    ineq = list(ineq)
    rows = dict(d=dims, w=identity, u=rank, c=joint, n=total, h=part)
    spec = [dict(w=d, d=-1)] + extra
    if k == 2 and asym:
        rows.update(
            b=C({keys[(3,)]: 1}),
            a=C({keys[(0,)]: 1, keys[(1,)]: 2, keys[(3,)]: 1}),
            x=C({keys[(1,)]: 2}),
        )
    for a in spec:
        f = C()
        for letter, coeff in a.items():
            f.update({v: coeff * t for v, t in rows[letter].items()})
        ineq.append(f)
    return blocks, lin, ineq, len(keys), next(iter(identity))


def cases():
    yield "one25", 1, False, 13, [dict(w=25, d=-2)]
    yield "one13", 1, False, 13, [dict(u=1, w=-10)]
    yield "two81", 2, False, 9, [dict(w=81, d=-10)]
    yield "small", 2, False, 9, [dict(w=9, u=-1)]
    yield "large", 2, False, 9, [dict(w=-12, u=1)]
    yield "shared", 2, False, 9, [dict(w=-5, c=1)]
    yield "low", 2, False, 9, [dict(w=-11, u=1), dict(w=1, c=-1)]
    yield "high", 2, False, 9, [dict(w=-11, u=1), dict(w=-3, c=1)]
    yield "minste", 2, False, 9, [dict(w=15, n=-1)]
    yield "maxste", 2, False, 9, [dict(w=-21, n=1)]
    yield "minpart", 2, True, 9, [dict(w=4, a=-1)]
    yield "maxpart", 2, True, 9, [dict(w=-8, a=1)]
    yield "cap", 2, True, 9, [dict(w=-3, b=1)]
    yield "minxor", 2, True, 9, [dict(w=1, x=-1)]
    yield "maxxor", 2, True, 9, [dict(w=-4, x=1)]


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


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the integer checks.")
    for name, k, asym, d, extra in cases():
        inputs = limits(k, asym, d, extra)
        with lzma.open(Path(__file__).with_name(name + ".xz"), "rt") as f:
            a, r = check(inputs, json.load(f))
        assert a + d * r < 0
        print(name, a, d * r)
