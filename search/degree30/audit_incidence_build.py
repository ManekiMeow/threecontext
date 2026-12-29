"""Audit the assembled incidence rows on the 30-event formal complex control.

No positivity is claimed for the indefinite input. Products and projection
orders are tested against the independent Gaussian-integer Gram.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations

from audit_minimum import CONTEXTS, ONE, E, I, R, averages, problem
from audit_twice import Geometry
from coupled import pair_names

import incidence
import incidence_projection as J


def audit():
    s = problem()
    s.mode = "focus"
    one = s.one
    gram, _, freq, energy, _, _ = averages(s)
    vals = {0: F(1)}

    def assign(f, v):
        if not f:
            assert not v
            return
        ((i, c),) = f.items()
        assert vals.setdefault(i, F(v, c)) == F(v, c)

    for key, pair in s.pairs.items():
        assign(pair.r, F(freq[key], ONE))
        for i, row in enumerate(pair.g):
            for j, x in enumerate(row):
                assign(x, F(gram[key, i, j], ONE))
    for k, i in s.ids.items():
        if k[0] == "energy":
            vals[i] = F(energy[k[1]], ONE)
    geo = Geometry(R, I, E, CONTEXTS, ONE)
    geo.L = geo.L**3
    scale = sum(R[i][i] for i in CONTEXTS[0])

    def ip(x, y):
        return F(geo.inner(x, y), 6 * scale * geo.L**4)

    def mul(c, v):
        return [(i, c * x, c * y) for i, x, y in v]

    vec, proj = geo.vector, geo.project
    M = defaultdict(Counter)
    pairs = Counter()
    for A, B, C in permutations(CONTEXTS):
        for i in A:
            p = F(R[i][i], scale)
            d = tuple(len(E[i] & set(Z)) for Z in (B, C))
            t = M[d]
            f = vec([i])
            state = mul(p, vec(A))
            u, v = proj(f, B), proj(f, C)
            z, w = proj(u, C), proj(v, B)
            U, V = u + mul(-1, proj(u, A)), v + mul(-1, proj(v, A))
            n, m = vec(E[i] & set(B)), vec(E[i] & set(C))
            Y, X = proj(n, C), proj(m, B)
            W = [f, n, m, u, v, Y, X, z, w]
            AW = [proj(x, A) for x in W]
            for a, x in enumerate(W):
                for b, y in enumerate(W):
                    t["T", a, b] += ip(x, y)
                    t["P", a, b] += 60 * ip(x, vec(A)) * ip(y, vec(A))
                    t["A", a, b] += ip(AW[a], AW[b])
            t["p2"] += 10 * p * p / 6
            t["q"] += ip(u, u) / p / 10
            t["K"] += ip(AW[3], u) / p / 10
            t["U"] += ip(AW[3], v) / p / 10
            t["qm"] += 6 * ip(n, n) * ip(u, u) / p
            t["sh"] += F(1, 6)
            for name, H, lst in [
                ("G", set(B) & E[i], [f, state, U, V, z]),
                ("N", set(B) - E[i], [w, state, U, V, z]),
            ]:
                for a, x in enumerate(lst):
                    for b, y in enumerate(lst):
                        t[name, a, b] += ip(proj(x, H), y) / p
            for dest, T in enumerate((A, B)):
                for j in T:
                    if i == j:
                        continue
                    deg = tuple(len(E[j] & set(Y)) for Y in ((A, C) if dest else (B, C)))
                    pj = F(R[j][j], scale)
                    if j in E[i]:
                        pairs["half", d, deg] += p * pj / 12
                    else:
                        h = tuple(len(E[j] & E[i] & set(Y)) for Y in ((C,) if dest else (B, C)))
                        pairs["prod", d, deg, h] += F(5, 6 * (9 + dest)) * p * pj
    degrees = {p.degree() for p in s.rows(0)}

    def block(d, name, n):
        return [[M[d][name, i, j] * one for j in range(n)] for i in range(n)]

    G = {d: block(d, "G", 5) for d in degrees}
    N = {d: block(d, "N", 5) for d in degrees}
    for dest in [0, 1]:
        for pair in s.rows(dest):
            d, h = pair.degree(), pair.degree(1)
            if pair.edges:
                key = tuple(sorted((d, h)))
                assign(s.var("d19", "half_product", key), pairs["half", d, h])
            else:
                label, _ = pair_names(pair, dest)
                c = tuple(v[2] for v in pair.counts[1 + dest :])
                assign(s.var("four", "product", (dest, label)), pairs["prod", d, h, c])
    a, b, c = len(s.blocks), len(s.eq), len(s.pos)
    aux = incidence.apply(s, G, N)
    mid = len(s.blocks)
    J.apply(s, G, N, aux)
    for k, i in s.ids.items():
        if k[0] == "twice":
            _, d, (a0, b0) = k
            if a0 < 5:
                a0, b0 = a0 + 4, b0 + 4
            vals[i] = M[d]["T", a0, b0]
        if k[:2] == ("four", "incA"):
            _, _, d, a0, b0 = k
            vals[i] = F(M[d]["A", a0, b0], 10)
        if k[:2] == ("d19", "half_second"):
            vals[i] = F(M[k[2]]["p2"], 2)
        if k[:2] == ("four", "mass2"):
            vals[i] = F(M[k[2]]["P", 1, 1], 64)
        if k[:2] == ("four", "mass_mix"):
            vals[i] = F(M[k[2]]["P", 1, 2], 64)
        if k[:2] == ("four", "qm"):
            vals[i] = F(M[k[2]]["qm"], 8)

    def val(x):
        return sum(vals[i] * v for i, v in x.items())

    for i, eq in enumerate(s.eq[b:]):
        assert val(eq) == 0, (i, val(eq))
    # Compare every entry in the projected blocks to vectors.
    j = mid
    for d in sorted(degrees):
        if d > d[::-1]:
            continue
        t = M[d]
        for x in range(9):
            for y in range(9):
                assert val(s.blocks[j][x][y]) == t["A", x, y]
                assert val(s.blocks[j + 1][x][y]) == 10 * t["A", x, y] - t["P", x, y], (d, x, y)
                if x * y:
                    assert val(s.blocks[j + 2][x - 1][y - 1]) == t["T", x, y] - t["A", x, y]
        j += 3 + (2 if d == d[::-1] else 4)
    assert j + 1 == len(s.blocks)
    print(
        "assembled formal data:",
        len(s.eq) - b,
        "identities and",
        j - mid,
        "projection blocks including",
        len(M),
        "degree classes",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    audit()
