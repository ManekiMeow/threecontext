"""Integer verifier for complementary contacts in dimension 10."""

import json
import lzma
from pathlib import Path
import functools as ft
from collections import Counter as C
from itertools import product, permutations, combinations_with_replacement

CASES = (5, 6, 4, 7, 3, 8, 2, 9, 1, 10)


def inputs(tcount):
    I = -1
    w, kernel, u, r = range(4)
    vertices = [(3, 3), (-3, 0), (-1, 0), (-2, 3)] + list(product(range(3), range(3)))
    p = list(range(len(vertices)))

    def typ(i):
        return vertices[i][1]

    def cover(i):
        return vertices[i][0]

    G = [
        [vertices.index((perm[c] if c in [0, 1, 2] else c, k)) for c, k in vertices]
        for perm in permutations(range(3))
    ]
    X = [i for i in p if cover(i) in [0, 1, 2]]
    D = [i for i in X if typ(i) == 2]
    O = [i for i in X if typ(i) == 0]
    L = [i for i in X if typ(i) == 1]
    cliques = [[i for i in X if cover(i) == c] for c in range(3)]

    def orth(i, j):
        if kernel in (i, j):
            return (j if i == kernel else i) in O + [u]
        if i == j:
            return False
        if cover(i) == cover(j):
            return True
        if w in (i, j):
            return r in (i, j) or u in (i, j)
        if u in (i, j):
            return False
        if r in (i, j):
            return False
        if typ(i) + typ(j) >= 4:
            return True
        return False

    def tri(t):
        return set(t) <= set(X) and sum(typ(i) for i in t) >= 3

    def norm(s):
        return min(s[i:] + s[:i] for i in range(len(s))) if s else s

    def act(s, a):
        return norm(tuple(a[x] if x >= 0 else x for x in s))

    def oa(q, a):
        return tuple(sorted((c, a[x] if x >= 0 else x) for c, x in q))

    keys = {}

    @ft.lru_cache(None)
    def E(word):
        """Index of the real cyclic trace, or None for a forced zero."""
        t = []
        for x in word:
            if x != I and (not t or t[-1] != x or x == u):
                t.append(x)
        if len(t) > 1 and t[0] == t[-1] and t[0] != u:
            t.pop()
        t = tuple(t)
        if any(orth(x, y) for x, y in zip(t, t[1:] + t[:1])):
            return None
        if len(t) == 3 and tri(t):
            return None
        idx = min(min(act(t, aa), act(t[::-1], aa)) for aa in G)
        return keys.setdefault(idx, len(keys))

    def mon(*word):
        return C({E(word): 1}) if E(word) != None else C()

    def lift(x, c=1):
        return ((c, x),)

    def pack(g, c=1):
        return tuple((c, x) for x in g)

    def comp(g):
        return lift(I) + pack(g, -1)

    def scale(g, c):
        return tuple((a * c, i) for a, i in g)

    def tr(*ops):
        out = C()
        for ts in product(*ops):
            a = 1
            ls = []
            for c, x in ts:
                a *= c
                ls.append(x)
            idx = E(tuple(ls))
            if idx != None:
                out[idx] += a
        return out

    def entry(Q, R, i, j):
        return tr(Q, lift(i), R, lift(j))

    blocks = []
    linear = []
    ineq = []
    identity = mon(0)
    dims = mon()
    for q in cliques:
        for i, j in product([I] + p, repeat=2):
            f = mon(w, i, j)
            for bi in q:
                f.subtract(mon(w, bi, i, j))
            linear.append(f)
    for i, j in product([I] + p, repeat=2):
        f = C()
        for bi in D:
            f.update(mon(w, bi, i, j))
        for bi in O:
            f.subtract(mon(w, bi, i, j))
        linear.append(f)
    for i in D:
        f = mon(i)
        f.subtract(C({E((w, i)): 5}))
        ineq.append(f)
    # Global sums
    B = pack(O)
    S = pack(L)
    H = pack(D)
    OO = B + lift(u, 2)
    TT = lift(w) + lift(r)
    LL = lift(I, 2) + TT + scale(OO, -2)
    DD = lift(I, 2) + OO + scale(TT, -2)

    def diff(a, *bc):
        f = C(a)
        for b, c in bc:
            f.update({i: c * x for i, x in b.items()})
        return f

    Lrest = LL + scale(S, -1)
    Drest = DD + scale(H, -1)
    W = lift(w)
    I0 = lift(I)
    v = lift(u, 2)
    pp = comp([kernel])  # projection onto the span of all omitted rays
    ineq.append(diff(tr(OO), (tr(pp), -1)))
    ops0 = [scale(pp, 3) + scale(OO, -2)]
    linear.append(diff(tr(TT), (identity, -tcount)))
    for n in range(4):
        for tail in product([OO, TT, pp], repeat=n):
            linear.append(diff(tr(TT, *tail), (tr(W, *tail), -tcount)))
    ineq.append(diff(C(), (identity, 10), (dims, -1)))
    for rest in [v, Lrest, Drest, OO, DD, LL, TT]:
        ineq.append(diff(tr(rest, rest), (tr(rest), -1)))
        ineq.append(diff(tr(rest, rest, rest), (tr(rest, rest), -2), (tr(rest), 1)))
    # Trace of (10 T O T - j T)^2 is nonnegative.
    for j in range(3, 14):
        ineq.append(
            diff(C(), (tr(TT, OO, TT, OO), 100), (tr(TT), j * j), (tr(TT, OO), -20 * j))
        )
    linear.append(diff(tr(TT, OO, OO), (tr(TT, OO), -1)))
    ops = (
        [I0]
        + ops0
        + list(map(lift, p))
        + [comp(c) for c in cliques]
        + [pack(c) + lift(w, -1) for c in cliques]
    )
    ops.extend([H, comp(D)])
    ops.extend(
        [
            lift(I, 3) + scale(B, -2) + scale(S, -1),
            lift(I, 3) + scale(H, -2) + scale(S, -1),
            lift(I) + lift(u, -1),
            lift(I) + lift(r, -1),
            lift(I) + lift(r, -1) + lift(w, -1),
            lift(I, 2) + scale(TT, -1),
            Lrest,
            Drest,
            LL,
            DD,
            OO,
        ]
    )
    for test in [I0, OO, TT, B, S, H, Lrest, Drest, v, lift(w), lift(r), comp([w, r])]:
        ineq.append(
            diff(
                C(),
                (tr(test, OO), 3),
                (tr(test, OO, OO), -3),
                (tr(test, OO, TT, OO), 1),
            )
        )
    for i, j in product([I] + p, repeat=2):
        for row in [Lrest, Drest]:
            linear.append(tr(W, row, lift(i), lift(j)))
    seen = set()

    def block(Q, R, letters):
        key = min(
            (
                tuple(sorted([oa(Q, a), oa(R, a)])),
                tuple(sorted(a[i] if i >= 0 else i for i in letters)),
            )
            for a in G
        )
        if key in seen:
            return
        seen.add(key)
        m = [i for i in letters if entry(Q, R, i, i)]
        cols = [entry(Q, R, i, j) for i in m for j in m]
        if cols:
            blocks.append((len(m), cols))

    for Q, R in combinations_with_replacement(ops, 2):
        if Q != lift(I) and Q != lift(w) and len(Q) > 1 and len(R) > 1:
            continue
        block(Q, R, [I] + p)
    for x in list(keys):
        if len(x) == 4 and (x[0] == x[2] or x[1] == x[3]):
            ineq.append(mon(*x))

    def uni(rows):
        known = set()
        out = []
        for f in rows:
            rr = {i: z for i, z in f.items() if z}
            key = tuple(sorted(rr.items()))
            if key and key not in known:
                out.append(rr)
                known.add(key)
        return out

    linear = uni(linear)
    ineq = uni(ineq)
    return blocks, linear, ineq, len(keys), next(iter(identity))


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
        raise SystemExit("Assertions required")
    for t in CASES:
        with lzma.open(Path(__file__).with_name(f"t{t}.xz"), "rt") as f:
            s, r = check(inputs(t), json.load(f))
        print(t, s + 10 * r)
        assert s + 10 * r < 0
