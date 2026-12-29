"""Smallest third context for a given pair pattern: reweighted trace over the pieces Y_R (primal problem)."""
import json, sys, numpy as np, scipy.sparse as sp, clarabel, time
from pair import rects, R2
d = json.load(open(sys.argv[1])); G = np.array(d['G'], bool); a, b = G.shape; n = a + b; its = int(sys.argv[2]); seed = int(sys.argv[3]); t0 = time.time()
rng = np.random.default_rng(seed); edges = [tuple(e) for e in np.argwhere(G)]; RR = rects(G); ne = len(edges)
# y on a rectangle: coordinates z on idx (all but the last column), y_last = sum sg*z
blk = [(S + [a + j for j in T[:-1]], a + T[-1]) for S, T in RR]; off = [ne]
for idx, _ in blk: off.append(off[-1] + len(idx) * (len(idx) + 1) // 2)
nv = off[-1]; tri = lambda p, q: q * (q + 1) // 2 + p; I, J, V, B = [], [], [], []; r = 0
def put(k, c): I.append(r); J.append(k); V.append(c)
glob = {}                                   # remainder M - sum Y, reduced by the pivot n-1 (its last row follows from the rest)
rows = {}
for q in range(n - 1):
    for p in range(q + 1): rows[p, q] = len(rows)
P = {k: [] for k in rows}
for e, (i, j) in enumerate(edges):
    j += a
    for u, v in ((i, i), (j, j), (i, j)):
        if v < n - 1: P[u, v].append((e, 1.))
for k, (idx, piv) in enumerate(blk):
    sg = [1 if i < a else -1 for i in idx]; full = idx + [piv]; L = len(idx)
    def ent(u, v):                          # y_u y_v in terms of the svec variables of block k
        cu = [(u, 1.)] if u < L else [(t, sg[t]) for t in range(L)]; cv = [(v, 1.)] if v < L else [(t, sg[t]) for t in range(L)]
        for x, cx in cu:
            for y, cy in cv: yield off[k] + tri(min(x, y), max(x, y)), cx * cy / (1 if x == y else R2)
    for u in range(L + 1):
        for v in range(L + 1):
            if full[u] <= full[v] < n - 1:
                for col, c in ent(u, v): P[full[u], full[v]].append((col, -c))
tot = []
for k, (idx, piv) in enumerate(blk):
    A_ = [t for t, i in enumerate(idx) if i < a]
    for x in A_:
        for y in A_:
            if x <= y: tot.append((off[k] + tri(x, y), 1. if x == y else R2))
for e in range(ne): put(e, 1.)
B.append(1.); r += 1
for col, c in tot: put(col, c)
B.append(1.); r += 1; cones = [clarabel.ZeroConeT(2)]
for (p, q) in rows:
    f = 1 if p == q else R2
    for col, c in P[p, q]: put(col, -c * f)
    B.append(0.); r += 1
cones.append(clarabel.PSDTriangleConeT(n - 1))
for k, (idx, _) in enumerate(blk):
    for t in range(off[k], off[k + 1]): put(t, -1.); B.append(0.); r += 1
    cones.append(clarabel.PSDTriangleConeT(len(idx)))
A = sp.csc_matrix((V, (I, J)), shape=(r, nv)); W = [np.eye(len(i)) for i, _ in blk]; eps = 1e-3
for it in range(its):
    c = np.zeros(nv)
    for k, (idx, _) in enumerate(blk):
        Q = W[k] if it else np.diag(rng.random(len(idx)))
        for q in range(len(idx)):
            for p in range(q + 1): c[off[k] + tri(p, q)] = Q[p, q] * (1 if p == q else R2)
    s = clarabel.DefaultSettings(); s.verbose = False; s.max_threads = 1
    sol = clarabel.DefaultSolver(sp.csc_matrix((nv, nv)), c / abs(c).max(), A, np.array(B), cones, s).solve(); x = np.array(sol.x); cnt = 0; ps = []
    for k, (idx, _) in enumerate(blk):
        L = len(idx); Y = np.zeros((L, L))
        for q in range(L):
            for p in range(q + 1): Y[p, q] = Y[q, p] = x[off[k] + tri(p, q)] / (1 if p == q else R2)
        w, U = np.linalg.eigh(Y); w = w.clip(0); cnt += (w > 1e-6).sum(); W[k] = (U / (w + eps)) @ U.T
        AA = [t for t, i in enumerate(idx) if i < a]; ps += [w[t] * U[AA, t].sum() ** 2 for t in range(L) if w[t] > 1e-6]
    eps = max(eps * .6, 1e-6); print(it, sol.status, 'third context', cnt, 'with state weight', sum(v > 1e-7 for v in ps), 'sum p', round(sum(ps), 6), round(time.time() - t0), 's', flush=True)
