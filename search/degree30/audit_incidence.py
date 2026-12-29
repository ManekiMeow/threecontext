"""Direct Gaussian-rational checks of incidence identities in both orientations."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations
from math import lcm

from audit_h33 import Data, h33, refined_h33
from audit_minimum import CONTEXTS, E, I, R
from audit_twice import Geometry


def audit(contexts, edges, real, imag, physical):
    n = len(real)
    mass = [real[i][i] for i in range(n)]
    scale = sum(mass[i] for i in contexts[0])
    geo = Geometry(real, imag, edges, contexts, scale * lcm(*mass) ** 2)
    geo.L = geo.L**2
    project, vec = geo.project, geo.vector
    count, aggregate = defaultdict(Counter), Counter()

    def mul(c, v):
        return [(i, c * x, c * y) for i, x, y in v]

    def inner(u, v):
        return F(geo.inner(u, v), scale * geo.L**4)

    for A, B, C in permutations(contexts):
        for i in A:
            p = F(mass[i], scale)
            d = tuple(len(edges[i] & set(Y)) for Y in (B, C))
            f, state = vec([i]), mul(p, vec(A))
            u, v = (project(f, T) for T in (B, C))
            z, w = project(u, C), project(v, B)
            U, V = u + mul(-1, project(u, A)), v + mul(-1, project(v, A))
            nB, nC = (vec(edges[i] & set(T)) for T in (B, C))
            a, b = project(nB, A), project(nC, A)
            Y, X = project(nB, C), project(nC, B)
            aggregate["edge1"] += inner(project(u, A), Y) - inner(a, w)
            aggregate["edge2"] += inner(project(u, A), X) - inner(z, X)
            alpha = inner(a, X)
            aggregate["alpha"] += alpha
            for y, vv, gg in [(nB, Y, u), (nC, X, v)]:
                SY = mul(2, project(y, A) + vv) + mul(-1, y) + mul(-3, mul(inner(y, y), vec(A)))
                w0 = project(gg, C if y is nB else B)
                SZ = mul(2, project(gg, A) + w0) + mul(-1, gg) + mul(-3, state)
                assert (
                    inner(SY, SY)
                    == inner(y, y) + 8 * inner(project(y, A), vv) - 9 * inner(y, y) ** 2
                )
                assert inner(SY, SZ) == inner(y, gg) + 4 * (
                    inner(project(y, A), w0) + inner(project(gg, A), vv)
                ) - 9 * p * inner(y, y)
                if physical:
                    sides = B if y is nB else C
                    D = sum(1 - 9 * F(mass[j], scale) for j in set(sides) & edges[i])
                    lhs = (D * inner(y, y) - inner(SY, SY)) * (D * inner(gg, gg) - inner(SZ, SZ))
                    assert lhs >= (D * inner(y, gg) - inner(SY, SZ)) ** 2
            Sf = mul(2, u + v) + mul(-1, f) + mul(-3, state)
            H = mul(2, [x for T in (A, B, C) for x in project(Sf, T)]) + mul(-3, Sf)
            assert inner(Sf, Sf) == p * (1 - 9 * p)
            count[d]["g"] += inner(nB, z)
            aggregate["d"] += inner(nB, nB)
            aggregate["B"] += inner(a, a)
            aggregate["C"] += inner(project(nB, C), nB)
            aggregate["a"] += inner(a, b)
            aggregate["e"] += inner(project(nB, C), project(nC, B))
            aggregate["h"] += inner(nB + nC + mul(-1, a + b), Sf)
            aggregate["h2"] += inner(f + mul(-1, state), Sf)
            aggregate["q"] += inner(u, u)
            aggregate["p2"] += p * p
            for sign in (-1, 1):
                N = nB + mul(sign, nC)
                N += mul(-1, project(N, A))
                aggregate["D", sign] += inner(N, N) / 2
                aggregate["W", sign] += inner(U, U + mul(sign, V)) / p
                aggregate["x", sign] += inner(N, U + mul(sign, V)) / 2
            for j in B:
                pj = F(mass[j], scale)
                fj = vec([j])
                edge = j in edges[i]
                t = 1 if edge else 4
                top = f if edge else w
                h = mul(t, top) + mul(-9, state) + mul(-4, U + V) + mul(4, z)
                assert project(h, [j]) == project(H, [j])
                if physical:
                    assert inner(project(h, [j]), h) <= p * (1 - 9 * p) * (1 - 9 * pj)
                if edge:
                    count[d]["rz"] += inner(fj, z)
                    aggregate["u"] += inner(fj, U)
                    aggregate["v"] += inner(fj, V)
                else:
                    k = len(edges[j] & edges[i] & set(C))
                    aggregate["mz"] += k * inner(fj, z)
                    aggregate["mw"] += k * inner(fj, w)
                    aggregate["mu"] += k * inner(fj, U)
                    aggregate["mvz"] += k * inner(fj, V + z)
            for j in A:
                k = len(edges[j] & edges[i] & set(B))
                fj = vec([j])
                aggregate["B2"] += k * inner(fj, u)
                aggregate["C2"] += k * inner(fj, v)
    for row in count.values():
        assert row["g"] == row["rz"]
    t = aggregate
    assert t["edge1"] == t["edge2"] == 0 and t["alpha"] == t["mz"]
    assert t["B2"] == t["B"] and t["C2"] == t["C"]
    assert t["mw"] == t["a"] == t["mvz"] and t["mu"] == -t["e"]
    assert t["h"] == 4 * (t["u"] + t["v"])
    assert t["h2"] == 4 * t["q"] - 6 - 3 * t["p2"]
    for z in (-1, 1):
        assert t["D", z] == t["d"] - t["B"] - z * t["a"]
        assert t["x", z] == t["u"] + z * t["v"]
        if physical:
            assert t["D", z] * t["W", z] >= 9 * t["x", z] ** 2
    print(
        sum(map(len, contexts)),
        "rays,",
        len(count),
        "degrees, identities verified, PSD control",
        physical,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    for f in (h33, refined_h33):
        sizes, G = f()
        T = Data(sizes, G)
        audit(T.C, T.E, G, [[0] * len(G) for _ in G], True)
    audit(CONTEXTS, E, R, I, False)
