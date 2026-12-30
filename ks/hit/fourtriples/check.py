"""Integer verifier for the lower bound of four triply used vertices."""

import json
import lzma
from pathlib import Path
import functools as ft
from collections import Counter as C
from itertools import product, permutations, combinations_with_replacement

CASES = ("pair", "wedge")


def inputs(case):
    assert case in CASES
    free = case == "wedge"
    I = -1
    w, unused, u, r = range(4)
    vertices = [(3, 3), (-3, 0), (-1, 0), (-2, 3)] + list(product(range(3), range(4)))
    z = len(vertices)
    vertices.append((-4, 0))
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
    T = [i for i in X if typ(i) == 3]
    P = D + T
    O = [i for i in X if typ(i) == 0]
    L = [i for i in X if typ(i) == 1]
    cliques = [[i for i in X if cover(i) == c] for c in range(3)]

    def orth(i, j):
        if z in (i, j):
            return (j if i == z else i) in [w, r] + T
        if unused in (i, j):
            return (j if i == unused else i) in O + [u]
        if i == j:
            return False
        if cover(i) == cover(j):
            return True
        if w in (i, j):
            return r in (i, j) or u in (i, j)
        if u in (i, j):
            return False
        if r in (i, j):
            return (j if i == r else i) in T and not free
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
        for bi in D + T + T:
            f.update(mon(w, bi, i, j))
        for bi in O:
            f.subtract(mon(w, bi, i, j))
        linear.append(f)
    for i in T + D:
        f = mon(i)
        if i in T:
            f.subtract(C({E((w, i)): 9}))
        else:
            f = C({E((i,)): 49, E((w, i)): -225})
        ineq.append(f)
    # Global sums
    B = pack(O)
    S = pack(L)
    H = pack(D)
    J = pack(T)
    OO = B + lift(u, 2)
    TT = lift(w) + J + lift(r)
    LL = lift(I, 2) + TT + scale(OO, -2)
    DD = lift(I, 2) + OO + scale(TT, -2)

    def diff(a, *bc):
        f = C(a)
        for b, c in bc:
            f.update({i: c * x for i, x in b.items()})
        return f

    Lrest = LL + scale(S, -1)
    Drest = DD + scale(H, -1)
    # Extra constraints valid after averaging over orientations of the edge.
    ineq.extend(
        [
            diff(tr(LL), (tr(S), -2)),
            diff(tr(DD), (tr(H), -2)),
            diff(tr(TT), (tr(J), -2)),
        ]
    )
    ineq.extend(
        [
            diff(tr(OO, OO), (tr(OO), -1), (tr(B, B), -2), (tr(B), 2)),
            diff(tr(LL, LL), (tr(LL), -1), (tr(S, S), -2), (tr(S), 2)),
        ]
    )
    ineq.extend(
        [
            diff(tr(OO, LL), (tr(B, S), -2)),
            diff(tr(OO, DD), (tr(B, H), -2)),
            diff(tr(OO, TT), (tr(B, J), -2)),
            diff(tr(LL, DD), (tr(S, H), -2)),
        ]
    )
    # Global cubics
    linear.append(diff(tr(TT, OO, OO), (tr(TT, OO), -1), (tr(TT, TT), -2), (tr(TT), 2)))
    linear.append(diff(tr(TT, TT, OO), (tr(TT, OO), -1), (tr(TT, TT), -2), (tr(TT), 2)))
    linear.append(diff(tr(TT, TT, TT), (tr(TT, TT), -3), (tr(TT), 2)))
    ineq.append(diff(tr(TT, TT), (tr(TT), -1), (tr(lift(w), J), -2)))
    W = lift(w)
    I0 = lift(I)
    v = lift(u, 2)
    pp = comp([unused])  # projection onto union of O
    ineq.append(diff(tr(OO), (tr(pp), -1)))
    ops0 = [scale(pp, 2) + scale(OO, -1)]

    Z = comp([z])
    ineq.append(diff(tr(OO), (tr(B), -1), (identity, -1)))
    ineq.append(diff(tr(B), (identity, -3)))
    ineq.append(diff(tr(J), (identity, -1)))
    for rest in [v, Lrest, Drest, OO, DD, LL, TT]:
        ineq.append(diff(tr(rest, rest), (tr(rest), -1)))
        ineq.append(diff(tr(rest, rest, rest), (tr(rest, rest), -2), (tr(rest), 1)))
    # Diagonal tests.  Tr(TOTO) is at least 4 f(T) + sum h_i^2.
    for j in range(3, 14):
        ineq.append(
            diff(
                C(),
                (tr(TT, OO, TT, OO), 100),
                (tr(TT, TT), -400),
                (tr(TT), 400 + j * j),
                (tr(TT, OO), -20 * j),
            )
        )
    ops = (
        [I0]
        + ops0
        + list(map(lift, p))
        + [comp(c) for c in cliques]
        + [pack(c) + lift(w, -1) for c in cliques]
    )
    for g in [D, T, P]:
        if g:
            ops.extend([pack(g), comp(g)])
    ops.extend(
        [
            lift(I, 4) + scale(B, -2) + scale(S, -1),
            lift(I, 3) + scale(H, -2) + scale(S, -1) + scale(J, -3),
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
    for i, j in product([I] + p, repeat=2):
        for row in [Lrest, Drest]:
            linear.append(tr(W, row, lift(i), lift(j)))
    A = TT + scale(J, -1)
    U = OO + S + H + J
    ops.append(lift(I, 2) + A + scale(U, -1))
    Z = comp([z])  # support T
    globalops = [I0, Z, OO, TT, LL, DD, pp, lift(unused), lift(z)]
    ineq.append(diff(C(), (identity, 3), (tr(TT), -1)))
    ineq.append(diff(C(), (identity, 10), (dims, -1)))
    linear.append(diff(tr(Z), (tr(TT), -1)))
    ops.extend([scale(Z, 3) + scale(TT, -2), scale(TT, 2) + scale(Z, -1)])
    ops.extend([lift(I, 7) + scale(OO, -4), scale(pp, 7) + scale(OO, -4)])
    E2 = diff(tr(TT, TT), (tr(TT), -1))
    if not free:
        ops.extend([scale(Z, 4) + scale(TT, -3), scale(TT, 3) + scale(Z, -2)])
    linear.append(diff(C(), (tr(J), 2), (identity, -3 if free else -2)))
    ineq.append(diff(C(), (identity, 4 if free else 2), (E2, -9)))
    for n in range(4):
        for tail in product([TT, OO, pp, Z], repeat=n):
            if free:
                linear.append(
                    diff(tr(J, *tail), (tr(TT, *tail), -1), (tr(J, *tail), 1))
                )
            else:
                linear.append(diff(tr(W, *tail), (tr(J, *tail), -1)))
            if n <= 2:
                linear.append(
                    diff(
                        C(),
                        (tr(TT, TT, *tail), 3 if free else 1),
                        (tr(TT, *tail), -3 if free else -1),
                        (tr(W, J, *tail), -4 if free else -1),
                        (tr(J, W, *tail), -4 if free else -1),
                    )
                )
    for Q in globalops:
        ineq.append(
            diff(
                C(),
                (tr(Q, TT), -7 if free else -8),
                (tr(Q, TT, TT), 18),
                (tr(Q, TT, TT, TT), -9),
            )
        )
    for Q in ops[:19] + globalops:
        ineq.append(diff(tr(Q, W), (tr(Q, W, J, W), -4 if free else -9)))
        ineq.append(diff(tr(Q, J), (tr(Q, J, W, J), -4 if free else -9)))
    if not free:
        ineq.append(diff(tr(lift(r)), (tr(lift(r), OO), -1)))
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
        with lzma.open(Path(__file__).with_name(f"{t}.xz"), "rt") as f:
            s, r = check(inputs(t), json.load(f))
        print(t, s + 10 * r)
        assert s + 10 * r < 0
