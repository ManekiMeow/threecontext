"""Exact traces for transversals through one ray and short lists of bases.

Each ordinary label is a cover number followed by k membership bits.
The extra label w is the root projection, I is the identity. In the five- or six-basis
case the labels 0,1,7 denote zero, one and two memberships respectively.
Run this file with Python 3 and assertions enabled.
"""

import json
import lzma
from pathlib import Path
import functools as ft
from collections import Counter as C
from itertools import product, permutations, combinations_with_replacement


@ft.lru_cache(4)
def build(k, mode):
    ranks = mode if isinstance(mode, tuple) else None
    five = mode in ("five", "five11part")
    six, triple = mode == "six", mode == "triple"
    # Same groups and contact restrictions as at a triple, allowing
    # nonorthogonal omitted groups and no extra operator or angle cap.
    loose = mode == "fivegap"
    triple = triple or loose
    four = mode in ("four", "fourpart", "fourpair")
    cross = mode in ("cross", "crosspart")
    mask = (1 << k) - 1
    w = 3 << k
    p = [x for x in range(w) if not ranks or ranks[x]]
    if five or six or triple or cross:
        assert k == 3
        p = [x for x in p if (x & mask) in (0, 1, 7)]
        if six or cross:
            p = [x for x in p if x & mask]
    allv = p + [w]
    I = -1
    G = []
    for pp in permutations(range(3)):
        if mode in ("cover", "crosspart", "fourpart", "five11part") and pp[0] != 0:
            continue
        for pm in permutations(range(k)):
            if (five or six or triple or cross) and pm != tuple(range(k)):
                continue
            if mode in ("pair", "fourpair") and (pp[0] != pm[0] or pp[1] != pm[1]):
                continue
            G.append(
                [
                    pp[x >> k] * (mask + 1)
                    + sum(1 << pm[j] for j in range(k) if (x >> j) & 1)
                    for x in range(w)
                ]
                + [w]
            )

    if ranks:
        G = [a for a in G if all(ranks[x] == ranks[a[x]] for x in p)]

    def lift(a):
        return ((1, a),)

    cliques = [[x for x in p if x >> k == i] for i in range(3)] + [
        [x for x in p if (x >> j) & 1] for j in range(k)
    ]
    if five or six or triple or cross:
        cliques = cliques[:3]
    ops = (
        [lift(I)]
        + list(map(lift, allv))
        + [lift(I) + tuple((-1, x) for x in q) for q in cliques]
        + [tuple((1, x) for x in q) + ((-1, w),) for q in cliques]
    )

    if four:
        assert k == 2
        outside = [x for x in p if (x & mask) == 0]
        doubles = [x for x in p if (x & mask) == mask]
        singles = [x for x in p if (x & mask) in (1, 2)]
        ops.append(
            ((4, I),) + tuple((-2, x) for x in outside) + tuple((-1, x) for x in singles)
        )
        ops.append(((2, I),) + tuple((-1, x) for x in outside))

    if five or triple:
        doubles = [x for x in p if (x & mask) == mask]
        outside = [x for x in p if (x & mask) == 0]
        for group in ([doubles] if triple else [doubles, outside]):
            ops.extend(
                [tuple((1, x) for x in group), lift(I) + tuple((-1, x) for x in group)]
            )

    if triple or mode == "five11part":
        # Positive operator 3I - 2O_ret - L_ret.
        singles = [x for x in p if (x & mask) == 1]
    if (triple and not loose) or mode == "five11part":
        ops.append(
            ((3, I),) + tuple((-2, x) for x in outside) + tuple((-1, x) for x in singles)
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
        if i == w or j == w or i == j:
            return True
        if (i >> k) == (j >> k):
            return False
        if triple:
            return i not in doubles or j not in doubles
        if six or cross:
            return True
        if five:
            return (i & mask) != (j & mask) or (i & mask) == 1
        return not i & j & mask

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
        if len(t) == 3 and w not in t:
            if triple:
                if sum(2 * (x in doubles) + (x in singles) for x in t) >= 3:
                    return None
            elif six or cross:
                if sum((x & mask) == mask for x in t) >= (2 if cross else 1):
                    return None
            elif five:
                if sorted(x & mask for x in t) != [0, 1, 1]:
                    return None
            elif (t[0] | t[1] | t[2]) & mask == mask:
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
    if ranks:
        assert k == 2 and len(ranks) == w
        for j in p:
            f = mon(j)
            f.subtract(C({E((w,)): ranks[j]}))
            linear.append(f)
        # Singleton exclusive groups in different covers must be in contact.
        # Neither endpoint can share a neighbour with the other in the third cover.
        for i, j in product(range(3), repeat=2):
            if i == j:
                continue
            x, y, z = 4 * i + 1, 4 * j + 2, 4 * (3 - i - j)
            if ranks[x] == ranks[y] == 1:
                linear.append(mon(x, z, y, z))
    identity = mon(w)
    dims = mon()

    for q in cliques:
        for i, j in product([I] + allv, repeat=2):
            f = mon(w, i, j)
            for b in q:
                f.subtract(mon(w, b, i, j))
            linear.append(f)
    if six or cross:
        for i, j in product([I] + allv, repeat=2):
            f = C()
            for b in p:
                if (b & mask) == (1 if cross else mask):
                    f.update(mon(w, b, i, j))
            f.subtract(mon(w, i, j))
            linear.append(f)
    if five or triple:
        for i, j in product([I] + allv, repeat=2):
            f = C()
            for b in doubles:
                f.update(mon(w, b, i, j))
            for b in outside:
                f.subtract(mon(w, b, i, j))
            linear.append(f)
    for i in p:
        if not cross and not loose and i & mask == mask:
            f = mon(i)
            f.subtract(C({E((w, i)): 5 if triple else 9}))
            ineq.append(f)
    if four:
        # (O - D - I) W = 0 for the retained groups.
        for i, j in product([I] + allv, repeat=2):
            f = C()
            for b in outside:
                f.update(mon(w, b, i, j))
            for b in doubles:
                f.subtract(mon(w, b, i, j))
            f.subtract(mon(w, i, j))
            linear.append(f)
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


def limits(k, mode, d, extra):
    blocks, lin, ineq, keys, identity, dims, rank, joint, total, part = build(k, mode)
    ineq = list(ineq)
    rows = dict(d=dims, w=identity, u=rank, c=joint, n=total, h=part)
    spec = [dict(w=d, d=-1)] + extra
    if mode in ("triple", "fivegap"):
        rows.update(
            a=C({keys[(7, 24)]: 3}),
            f=C({keys[(0, 8)]: 6}),
            o=C({keys[(0,)]: 3}),
        )
    if mode == "five11part":
        rows.update(o=C({keys[(0,)]: 1}))
    if mode == "crosspart":
        rows.update(a=C({keys[(7,)]: 1}))
    if k == 2 and mode in ("pair", "fourpair"):
        rows.update(y=C({keys[(1, 6)]: 1}))
    if mode == "fourpart":
        rows.update(z=C({keys[(4, 8)]: 1}))
    if k == 2 and mode in ("cover", "fourpart"):
        rows.update(
            b=C({keys[(3,)]: 1}),
            o=C({keys[(0,)]: 1}),
            a=C({keys[(0,)]: 1, keys[(1,)]: 2, keys[(3,)]: 1}),
            x=C({keys[(1,)]: 2}),
        )
    for a in spec:
        f = C()
        for letter, coeff in a.items():
            f.update({v: coeff * t for v, t in rows[letter].items()})
        ineq.append(f)
    return blocks, lin, ineq, len(keys), next(iter(identity))


def profiles():
    # Order within a part is outside, S-only, T-only, both.
    # Form every labelled triple before quotienting by the two symmetries.
    types = [
        (o, e, f, b)
        for o, e, f, b in product((2, 3), (1, 2), (1, 2), range(3))
        if e + f <= 3 and 5 <= o + e + f + b <= 7
    ]
    labelled = 0
    representatives = set()
    for x in product(types, repeat=3):
        o, e, f, b = map(sum, zip(*x))
        u = e + f + b
        if not (1 <= b <= 4 and (u == 10 or u == 11 and b == 2) and 16 <= o + u <= 20):
            continue
        labelled += 1
        direct = tuple(sorted(x))
        swapped = tuple(sorted((o, f, e, b) for o, e, f, b in x))
        representatives.add(sum(min(direct, swapped), ()))
    assert labelled == 1116 and len(representatives) == 117
    yield from sorted(representatives)


def cases():
    yield "one25", 1, "all", 13, [dict(w=25, d=-2)]
    yield "one13", 1, "all", 13, [dict(u=1, w=-10)]
    yield "two81", 2, "all", 9, [dict(w=81, d=-10)]
    yield "small", 2, "all", 9, [dict(w=9, u=-1)]
    yield "large", 2, "all", 9, [dict(w=-12, u=1)]
    yield "shared", 2, "all", 9, [dict(w=-5, c=1)]
    yield "low", 2, "all", 9, [dict(w=-11, u=1), dict(w=1, c=-1)]
    yield "high", 2, "all", 9, [dict(w=-11, u=1), dict(w=-3, c=1)]
    yield "minste", 2, "all", 9, [dict(w=15, n=-1)]
    yield "maxste", 2, "all", 9, [dict(w=-21, n=1)]
    yield "minpart", 2, "cover", 9, [dict(w=4, a=-1)]
    yield "maxpart", 2, "cover", 9, [dict(w=-8, a=1)]
    yield "cap", 2, "cover", 9, [dict(w=-3, b=1)]
    yield "minxor", 2, "cover", 9, [dict(w=1, x=-1)]
    yield "maxxor", 2, "cover", 9, [dict(w=-4, x=1)]
    yield "few", 2, "cover", 9, [dict(w=1, o=-1)]
    yield "many", 2, "cover", 9, [dict(w=-4, o=1)]
    yield "miss", 2, "pair", 9, [dict(y=-1)]

    yield "fivegap", 3, "fivegap", 11, [dict(w=21, d=-2, f=-14)]
    yield "five11low", 3, "five11part", 11, [dict(w=3, n=-1, u=1)]
    yield "five11high", 3, "five11part", 11, [dict(w=-5, n=1, u=-1)]
    yield "five11cap", 3, "five11part", 11, [
        dict(w=-2, o=1), dict(w=4, n=-1, u=1), dict(w=-4, n=1, u=-1)
    ]
    yield "five108", 3, "five", 11, [dict(w=108, d=-10)]
    yield "six124", 3, "six", 13, [dict(w=124, d=-10)]
    yield "cross0", 3, "cross", 9, [dict(w=9, c=-1)]
    yield "cross1", 3, "crosspart", 9, [dict(w=-4, a=1)]
    yield "lowh", 3, "triple", 9, [dict(w=2, a=-3)]
    yield "lowO", 3, "triple", 9, [dict(w=3, f=-8), dict(w=4, o=-1)]
    yield "highO", 3, "triple", 9, [dict(w=3, f=-8), dict(w=-5, o=1)]
    yield "four/joint", 2, "four", 10, [dict(c=-1)]
    yield "four/ten", 2, "four", 10, [dict(w=9, u=-1)]
    yield "four/single", 2, "fourpart", 10, [dict(w=1, x=-1)]
    yield "four/omitted", 2, "fourpart", 10, [dict(w=1, o=-1)]
    yield "four/five", 2, "fourpart", 10, [dict(w=4, a=-1)]
    yield "four/allpairs", 2, "fourpair", 10, [dict(y=-1)]
    yield "four/oo", 2, "fourpart", 10, [dict(z=-1)]
    yield "four/d5", 2, "fourpart", 10, [dict(w=-6, c=1)]
    yield "four/s6d1", 2, "fourpart", 10, [dict(w=6, n=-1, u=1), dict(w=1, b=-1)]
    seven = [dict(w=7, n=-1, u=1), dict(b=-1)]
    yield "four/s7d0u10", 2, "fourpart", 10, seven + [dict(w=10, u=-1)]
    seven3 = seven[::-1] + [dict(w=-3, o=1)]
    yield "four/d0o3t4", 2, "fourpart", 10, seven3 + [dict(w=-4, c=1)]
    yield "four/d0o3l3", 2, "fourpart", 10, seven3 + [dict(w=-3, x=1)]
    yield "four/d0o3u12", 2, "fourpart", 10, seven3 + [dict(w=-12, u=1)]
    for ranks in profiles():
        yield "cases/" + "".join(map(str, ranks)), 2, ranks, 9, []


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
    for name, k, mode, d, extra in cases():
        inputs = limits(k, mode, d, extra)
        with lzma.open(Path(__file__).parent / (name + ".xz"), "rt") as f:
            certificate = json.load(f)
            a, r = check(inputs, certificate)
        if name == "one13":
            # Use 157/12 in place of 13 in the dimension inequality.
            assert 12 * (a + 14 * r) + certificate[1][-2] < 0
        assert a + d * r < 0
        print(name, a, d * r)
