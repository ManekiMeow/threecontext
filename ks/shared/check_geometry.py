"""Finite exact checks of Hermitian-unital counts used in unital.md.

This checks the geometric identities at small q only. It does not test the
asymptotic path inequalities or require sign codes at these small sizes.
"""

from collections import Counter
import sys


def run(q):
    # F_q[t]/(t^2-g) encoded as a+qb for a+tb, for q odd prime
    g = next(x for x in range(2, q) if pow(x, (q - 1) // 2, q) == q - 1)
    Q = q * q
    F = range(Q)
    conj = [a % q + q * ((-(a // q)) % q) for a in F]
    add = [[(a % q + b % q) % q + q * ((a // q + b // q) % q) for b in F] for a in F]
    neg = [(-a) % q + q * ((-(a // q)) % q) for a in F]
    mul = [
        [
            (a % q * (b % q) + g * (a // q) * (b // q)) % q
            + q * ((a % q * (b // q) + a // q * (b % q)) % q)
            for b in F
        ]
        for a in F
    ]
    inv = [0] + [next(b for b in F if mul[a][b] == 1) for a in range(1, Q)]

    def dot(v, w):
        return add[add[mul[conj[v[0]]][w[0]]][mul[conj[v[1]]][w[1]]]][
            mul[conj[v[2]]][w[2]]
        ]

    def cross(v, w):
        c = [
            conj[
                add[mul[v[(i + 1) % 3]][w[(i + 2) % 3]]][
                    neg[mul[v[(i + 2) % 3]][w[(i + 1) % 3]]]
                ]
            ]
            for i in range(3)
        ]
        b = inv[next(x for x in c if x)]
        return tuple(mul[b][x] for x in c)

    pts = [(1, i, j) for i in F for j in F] + [(0, 1, j) for j in F] + [(0, 0, 1)]
    U = {p for p in pts if dot(p, p) == 0}
    assert len(U) == q**3 + 1
    L = set(pts) - U
    assert len(L) == q * q * (q * q - q + 1)
    pencil = {x: set() for x in U}
    sec = {l: set() for l in L}
    for l in L:
        for x in U:
            if not dot(x, l):
                pencil[x].add(l)
                sec[l].add(x)
        assert len(sec[l]) == q + 1
    assert all(len(v) == q * q for v in pencil.values())
    a = min(L)
    reps = {}
    for c in sorted(L - {a}):
        ip = dot(a, c)
        v = mul[mul[ip][conj[ip]]][inv[mul[dot(a, a)][dot(c, c)]]]
        reps.setdefault(v, c)
    assert len(reps) == q
    counts = Counter()
    for c in reps.values():
        P = cross(a, c)
        G = {cross(x, y) for x in sec[a] - sec[c] for y in sec[c] - sec[a]}
        if P in U:
            assert len(G) == q * q
            H = pencil[P] - {a, c}
            assert len(H) == q * q - 2
            for b in G:
                dis = [d for d in G if not (sec[b] & sec[d])]
                assert len(dis) == (q - 1) ** 2
                assert sum(not dot(cross(b, d), P) for d in dis) == q - 1
                assert sum(bool(sec[b] & sec[d]) for d in H) == q - 1
            for b in H:
                assert sum(bool(sec[b] & sec[d]) for d in G) <= q
            counts["intersecting"] += 1
        else:
            assert len(G) == (q + 1) ** 2
            for b in G:
                X = cross(b, P)
                fixed = X in U
                special = 0
                negative = 0
                positive = 0
                new = set()
                for d in G - {b}:
                    R = cross(b, d)
                    if R in U:
                        if R not in sec[a] and R not in sec[c]:
                            positive += 1
                            new.add(R)
                    elif dot(R, P):
                        negative += 1
                    else:
                        assert R == X
                        special += 1
                    assert (R == X) == (not dot(R, P))
                assert positive == q - 1 + fixed
                assert negative == positive * (q - 1)
                assert special == (0 if fixed else q)
                assert len(new) == (1 if fixed else q - 1)
                counts["fixed" if fixed else "paired"] += 1
    print(
        "q",
        q,
        "unital points",
        len(U),
        "secants",
        len(L),
        "pair representatives",
        len(reps),
        counts,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    for q in map(int, sys.argv[1:] or [3, 5, 7, 11]):
        run(q)
