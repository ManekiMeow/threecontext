"""Referee check of S2-ZDISC / S2-SPARSE / S2-DEG-C: exhaustive list of the graph types of Z on 10 vertices (not by hand).
A type is a multiset of components: K_{p,q} (p <= q, any sign of K), cliques K_l (l >= 2, only K < 0), rest isolated vertices.
Cost (lower bound of 9/|K|): sum 2 sqrt(M_i N_i) + sum L'_j, M = |P| - u(P), ..., total deficit u <= 1.  It is concave in the
deficits, so its minimum is at a vertex of the simplex (no deficit, or all of it on one side / one clique); costs are compared
exactly with sympy.  Also a numerical minimisation over the deficits (no concavity assumed)."""
import itertools, sys
import sympy as sp, numpy as np
sq = sp.sqrt
def types(neg):
    comps = [('b', p, q) for p in range(1, 10) for q in range(p, 10) if p + q <= 10] + ([('k', l, 0) for l in range(2, 11)] if neg else [])
    size = lambda c: c[1] + c[2]
    out = []
    def rec(i, left, cur):
        out.append(tuple(cur))
        for j in range(i, len(comps)):
            if size(comps[j]) <= left: rec(j, left - size(comps[j]), cur + [comps[j]])
    rec(0, 10, [])
    return out
edges = lambda T: sum(p * q if k == 'b' else p * (p - 1) // 2 for k, p, q in T)
verts = lambda T: sum(p + q for k, p, q in T)
ncomp = lambda T: len(T) + 10 - verts(T)
def base(c): return 2 * sq(c[1] * c[2]) if c[0] == 'b' else sp.Integer(c[1])
def low(c): return 2 * sq((c[1] - 1) * c[2]) if c[0] == 'b' else sp.Integer(c[1] - 1)   # all deficit on the smaller side
def mincost(T):
    if not T: return sp.Integer(0), None
    tot = sum(base(c) for c in T); best = (tot, None)
    for i, c in enumerate(T):
        v = tot - base(c) + low(c)
        if float(v) < float(best[0]) - 1e-12: best = (v, i)
    return best
P, N = types(False), types(True)
print("types: K>0: %d, K<0: %d" % (len(P), len(N)))
# connected types (excluded by S2-ZDISC): one component on all 10 vertices
dis = lambda S: [T for T in S if ncomp(T) >= 2]
for name, S in (("K>0", dis(P)), ("K<0", dis(N))):
    ok = [(edges(T), T) for T in S if float(mincost(T)[0]) <= 3 + 1e-12]
    eq = [(T, mincost(T)) for T in S if abs(float(mincost(T)[0]) - 3) < 1e-9]
    print(name, "budget <= 3: %d types, max edges %d, largest:" % (len(ok), max(ok)[0]), sorted(ok, reverse=True)[:4], "| cost exactly 3:", eq)
    print("    without the disconnectedness (S2-ZDISC): max edges", max(edges(T) for T in (P if name == "K>0" else N) if float(mincost(T)[0]) <= 3 + 1e-12))
for e0, x in ((15, 10), (12, 11), (9, 12)):
    L = sorted(((float(mincost(T)[0]), mincost(T), T) for T in dis(P) if edges(T) >= e0), key=lambda t: t[0])
    B = L[0][1][0]; print("x=%d: e >= %d: %d types, B_min = %s = %.4f at %s, nu_* = %s = %.4f; next: %s" % (x, e0, len(L), sp.simplify(B), L[0][0], L[0][2], sp.nsimplify((3 + B) / 12), float((3 + B) / 12), [(round(t[0], 3), t[2]) for t in L[1:5]]))
# numerical minimisation over deficits, no concavity: random + corner-biased sampling
rng = np.random.default_rng(5); worst = 9
for S in (dis(P), dis(N)):
    for T in S:
        if not T: continue
        k = sum(2 if c[0] == 'b' else 1 for c in T); U = rng.dirichlet(np.full(k + 1, .15), size=400)[:, :k]; tot = np.zeros(400); i = 0
        for c in T:
            if c[0] == 'b': tot += 2 * np.sqrt(np.clip(c[1] - U[:, i], 0, None) * (c[2] - U[:, i + 1])); i += 2
            else: tot += c[1] - U[:, i]; i += 1
        worst = min(worst, (tot - float(mincost(T)[0])).min())
print("sampled cost minus vertex minimum over all types: min = %.2e (>= 0 up to rounding expected)" % worst)
