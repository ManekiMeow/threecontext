"""Relaxation: the third context is replaced by one operator 0 <= P <= 1 with P psi = psi and <g_a|P|g_b> = 0 on every edge ab
(true for the projection onto a third context, because the graph has no triangle).  Dual: min lam, W >= 0 with
W_aa + W_bb + 2 W_ab = lam on edges and W - J_A + (free entries on edges) >= 0, both on the vectors with equal half sums."""
import numpy as np, scipy.sparse as sp, clarabel, json, sys, time
R2 = 2 ** .5
def value(G, tol=1e-8):
    G = np.asarray(G, bool); a, b = G.shape; n = a + b; m = n - 1
    if (G.sum(0) == 0).any() or (G.sum(1) == 0).any(): return 0., None
    vid = {}
    for i in range(m):
        for j in range(i, m): vid[i, j] = len(vid)
    E = [tuple(e) for e in np.argwhere(G)]; lam = len(vid); eid = {(i, a + j): lam + 1 + k for k, (i, j) in enumerate(E)}; nv = lam + 1 + len(E)
    I = []; J = []; V = []; B = []; r = 0
    def w(i, j): return None if max(i, j) == n - 1 else vid[min(i, j), max(i, j)]
    for i, j in E:
        for k, c in ((w(i, i), 1), (w(a + j, a + j), 1), (w(i, a + j), 2), (lam, -1)):
            if k is not None: I.append(r); J.append(k); V.append(c)
        B.append(0.); r += 1
    sg = [1] * a + [-1] * (b - 1)
    for second in (False, True):
        for q in range(m):
            for p in range(q + 1):
                f = 1 if p == q else R2; T = [(w(p, q), 1)]
                if second:
                    if (p, q) in eid: T.append((eid[p, q], 1))
                    if (p, m) in eid: T.append((eid[p, m], sg[q]))
                    if (q, m) in eid: T.append((eid[q, m], sg[p]))
                for k, c in T: I.append(r); J.append(k); V.append(-c * f)
                B.append(-f if second and p < a and q < a else 0.); r += 1
    A = sp.csc_matrix((V, (I, J)), shape=(r, nv)); q = np.zeros(nv); q[lam] = 1
    s = clarabel.DefaultSettings(); s.verbose = False; s.tol_gap_abs = s.tol_gap_rel = s.tol_feas = tol; s.max_threads = 1
    sol = clarabel.DefaultSolver(sp.csc_matrix((nv, nv)), q, A, np.array(B), [clarabel.ZeroConeT(len(E)), clarabel.PSDTriangleConeT(m), clarabel.PSDTriangleConeT(m)], s).solve()
    X = np.zeros((a, b))
    for (i, j), v in zip(E, np.array(sol.z)[:len(E)]): X[i, j] = v
    return sol.obj_val, X * np.sign(X.sum() or 1)
if __name__ == '__main__':
    from pair import h33
    for name, G in [('H33 (9,12)', h33()), ('H33 (12,12)', np.kron(np.eye(4), 1 - np.eye(3)).astype(bool))] + [(f, np.array(json.load(open(f))['G'], bool)) for f in ('best_10_11_1.json', 'best_10_10_1.json', 'best_9_10_1.json')]:
        t = time.time(); print(name, 'relaxed value', round(value(G)[0], 8), round(time.time() - t, 2), 's', flush=True)
