"""Referee: combinatorial part of R6-GOOD8(b),(c),(e) by brute force.
A graph with vertex cover number >= 3 contains a tau-critical subgraph with tau = 3, which has at most 6 vertices (Erdos-Hajnal-Moon / Hajnal: |V| <= 2 tau).
So it suffices that every graph on 6 vertices with tau >= 3 contains 3K2, or a 2-star plus a disjoint edge, or K4.  Also a direct LP check:
for every graph on 6 vertices with tau >= 3, minimal total weight u >= 0 with pair > 2/5, 2-star > 3/5, triangle > 3/4 is >= 1 (LP over all sub-configurations)."""
import itertools, numpy as np
from scipy.optimize import linprog
n = 6; EE = list(itertools.combinations(range(n), 2)); bad = 0; tau3 = 0; seen = {}; mincost = 9; nonstar_min = 9
def canon(es):
    return min(tuple(sorted(tuple(sorted((p[a], p[b]))) for a, b in es)) for p in itertools.permutations(range(n)))
def tau(es):
    for k in range(n):
        if any(all(a in T or b in T for a, b in es) for T in itertools.combinations(range(n), k)): return k
def lp(es):
    A = []; b = []; S = set(es)
    for a, c in es: r = np.zeros(n); r[[a, c]] = 1; A.append(-r); b.append(-.4)
    for v in range(n):
        nb = [w for w in range(n) if (min(v, w), max(v, w)) in S]
        for x, y in itertools.combinations(nb, 2): r = np.zeros(n); r[[v, x, y]] = 1; A.append(-r); b.append(-.6)
    for x, y, z in itertools.combinations(range(n), 3):
        if {(x, y), (y, z), (x, z)} <= S: r = np.zeros(n); r[[x, y, z]] = 1; A.append(-r); b.append(-.75)
    return linprog(np.ones(n), A_ub=np.array(A), b_ub=np.array(b), bounds=[(0, None)]*n).fun
classes = set()
deg_seen = {}
for mask in range(1, 1 << len(EE)):
    es = [EE[i] for i in range(len(EE)) if mask >> i & 1]
    deg = [0]*n
    for a, b in es: deg[a] += 1; deg[b] += 1
    if any(deg[i] < deg[i+1] for i in range(n-1)): continue          # sorted degree sequence: every class has such a labelling
    S = set(es); t = tau(es)
    three = any(len(set(a+b+c)) == 6 for a, b, c in itertools.combinations(es, 3))
    star2 = any(len(set(a+b)) == 3 and not (set(a+b) & set(c)) for a, b in itertools.combinations(es, 2) for c in es)
    k4 = any(all(e in S for e in itertools.combinations(q, 2)) for q in itertools.combinations(range(n), 4))
    if t >= 3:
        tau3 += 1
        if not (three or star2 or k4): bad += 1
    key = (tuple(deg), t, len(es))
    if key in deg_seen and deg_seen[key] > 60: continue
    deg_seen[key] = deg_seen.get(key, 0) + 1
    val = lp(es)
    if t >= 3: mincost = min(mincost, val)
    star = any(all(v in e for e in es) for v in range(n))
    if not star: nonstar_min = min(nonstar_min, val)
print("graphs on 6 vertices (degree-sorted labellings) with tau >= 3:", tau3, " without a forbidden configuration:", bad)
print("LP: minimal total u over sampled graphs with tau >= 3: %.4f (strict bounds => > this)   non-star graphs: minimal total u %.4f" % (mincost, nonstar_min))
