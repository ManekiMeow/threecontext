"""Upper bound on the number of edges between two positive tens."""

import gzip
import json
import sys
from itertools import product, combinations_with_replacement
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

from local import verdict
from unequal import total, Bank, Form
from tt_29 import problem
from tt_30 import check, certificate

FILE = Path(__file__).with_suffix(".json.gz")
A = (4,) + (5,) * 9
B = (4, 4) + (5,) * 7 + (6,)


def pairs():
    for d, e in combinations_with_replacement(range(1, 9), 2):
        if d == 1 and e < 3:
            continue
        for m in range(max(0, d + e - 10), min(d - (d == e), 5) + 1):
            yield d, e, m


def cap(i):
    if i <= 4:
        return [0, Fraction(9, 25), Fraction(19881, 23425), 1, 1][i]
    return Fraction((i - 1) * (10 - i), 3 * (i + 2))


def sequences(edges):
    for P in combinations_with_replacement(range(1, 9), 10):
        if sum(P) == edges and sum(cap(i) for i in P) >= 9:
            yield P


def base(profiles, floor=0):
    # The third size here is a placeholder. No size-dependent methods are used.
    s = Bank((10, 10, 11))
    r = s.one
    T = defaultdict(Form)

    def link(key, x, n=1):
        T[key].add(x, n)

    for k, (d, e, m) in enumerate(profiles):
        t = s.var(k, "t")
        s.pos.append(t)
        C = (10 - d - e + m, d - m, e - m, m)
        L = [(0, 1), (0, 2)] + [(1, h) for h, v in enumerate(C) if v]
        I = range(len(L))
        B = list(I)[2:]
        p = [s.var(k, "p", i) for i in I]
        for i, (side, h) in enumerate(L):
            b = C[h] if side else 1
            s.pos.extend([p[i], b * t - p[i]])
        s.eq.append(total(p[i] for i in B) - 9 * t)

        def X(i, j):
            if i == j:
                return p[i]
            i, j = sorted((i, j))
            if i >= 2 or j < 2 or not (L[j][1] & (1 << i)):
                return Form()
            return s.var(k, "x", i, j)

        def var(h, i, j):
            return s.var(k, "w", h, min(i, j), max(i, j))

        W = [[Form() for i in I] for j in I]
        for h in range(4):
            J = [i for i, (side, b) in enumerate(L) if bool(b & h) == (side == 0)]
            if not any(j in B for j in J):
                continue
            s.blocks.append([[var(h, i, j) for j in J] for i in J])
            for i, j in product(J, repeat=2):
                W[i][j].add(var(h, i, j))
        s.blocks.append([[X(i, j) - W[i][j] for j in I] for i in I])
        for i in I:
            s.eq.append(total(W[i][j] for j in B) - p[i])
        N = [[j for j in B if L[j][1] >> i & 1] for i in range(2)]

        def Q(U, V):
            return total(W[i][j] for i in U for j in V)

        inter = [j for j in B if L[j][1] == 3]
        for i, l in enumerate((d, e)):
            j = 1 - i
            s.eq.append(total(X(i, y) for y in B) - p[i])
            link("norm", t)
            link("edges", t, l)
            link("mass", 10 * p[i] - 9 * t)
            link("inc", total(p[u] for u in N[i]) - l * p[i])
            link("pair", (9 * m - l * (l - 1)) * t)
            link("share", 9 * total(p[u] for u in inter) - l * (l - 1) * p[i])
            link("edge", 9 * total(X(i, u) for u in inter) - (l - 1) * p[i])
            link("W2", 9 * m * W[i][j] + l * W[i][i] - Q(N[i], N[i]))
            link("W3", 9 * Q([i], N[j]) - l * p[i])
            link("W4", 9 * (m * m - m) * W[i][j] + l * (l - 1) * W[i][i] - 9 * Q(inter, inter))
            link("B", 9 * Q(N[i], N[j]) + Q(N[i], N[i]))
            link("B2", p[i], l * l)
            if l == 1:
                s.pos.append(9 * t - 25 * p[i])
            if l == 2:
                s.pos.append(19881 * t - 23425 * p[i])
            link(("wd", l), 9 * W[i][j] + W[i][i] - p[i])
            link(("pd", l), 9 * p[j] + p[i] - 9 * t)
            link(("xd", l), 9 * total(X(j, u) for u in inter) + p[i] - total(p[u] for u in N[i]))
    s.eq.extend(q for key, q in T.items() if key not in ["B", "B2", "edges", "norm"])
    s.pos.append(T["B2"] - T["B"])
    s.eq.append(T["norm"] - 2 * r)
    if floor:
        s.pos.append(5 * T["edges"] - floor * r)
    return s


def combined(P, fixed=None):
    # Match the two marks' degrees and the mass at the first mark.
    stage = fixed is not None
    seqs = P + ([fixed] if stage else [])
    L = [
        (d, e, m)
        for d, e, m in pairs()
        if any(d in R and e in R and (d != e or R.count(d) >= 2) for R in seqs)
    ]
    s = base(L)
    for l in range(len(P)):
        q = s.var("lambda", l)
        s.pos.append(q)
    s.eq.append(total(s.var("lambda", l) for l in range(len(P))) - s.one)
    vals = [s.var("lambda", l) for l in range(len(P))] + ([s.one] if stage else [])
    for l, R in enumerate(seqs):
        W = []
        for d, c in Counter(R).items():
            w = s.var("ds", l, d)
            s.pos.append(c * vals[l] - w)
            s.pos.append(w)
            W.append(w)
        s.eq.append(total(W) - 9 * vals[l])
    for d in range(1, 10):
        for h in range(1, 10):
            s.eq.append(
                (180 if stage else 90)
                * total(
                    s.var(i, "t")
                    for i, (a, b, m) in enumerate(L)
                    for j in range(2)
                    if ((a, b) if j == 0 else (b, a)) == (d, h)
                )
                - 2
                * total(R.count(d) * (R.count(h) - (h == d)) * vals[l] for l, R in enumerate(seqs))
            )
            s.eq.append(
                (90 if stage else 45)
                * total(
                    s.var(i, "p", j)
                    for i, (a, b, m) in enumerate(L)
                    for j in range(2)
                    if ((a, b) if j == 0 else (b, a)) == (d, h)
                )
                - total(
                    (R.count(h) - (h == d)) * s.var("ds", l, d)
                    for l, R in enumerate(seqs)
                    if d in R
                )
            )
    s.dedup()
    return s


def models():
    s = base(list(pairs()), 50)
    s.dedup()
    yield s
    P = list(sequences(49))
    yield combined([p for p in P if p != A])
    yield combined([p for p in P if p not in [A, B]], A)


def run(create=False):
    if not __debug__:
        raise ValueError("use ordinary assertions")
    if create:
        from generate import solve, round_dual

        data = []
    else:
        data = json.loads(gzip.decompress(FILE.read_bytes()))
    for i, s in enumerate(models()):
        if create:
            z = solve(
                s, options={"direct_solve_method": "faer", "static_regularization_constant": 1e-6}
            )
            data.append(round_dual(s, z))
        if not verdict(s, data[i]):
            raise ValueError(i)
        print("verified", len(s.ids), "variables,", len(s.blocks), "Gram blocks", flush=True)
    for q in (A, B):
        i += 1
        s = problem([dict(Counter(P)) for P in (q, A)])
        if create:
            data.append(certificate(s))
        print("reflected", s.size, check(s, data[i]), flush=True)
    if i + 1 != len(data):
        raise ValueError("coverage")
    if create:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    run("--generate" in sys.argv)
