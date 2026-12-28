"""Two contexts of sizes a, b with overlap pattern G and an UNRESTRICTED third context.
value(G) = largest squared norm of the projection of psi onto the span of a third context (triangle-free with G);
it equals 1 iff some three-context paradox has this pair (support inside G).  Solved in the dual:
min lam: W >= 0, W_aa + W_bb + 2 W_ab = lam on edges, y'Wy >= (y.1_A)^2 for y on a zero rectangle with equal half sums."""
import numpy as np, scipy.sparse as sp, clarabel, sys, time
R2 = 2 ** .5
def rects(G):
    a, b = G.shape; row = [int(sum(1 << j for j in range(b) if G[i, j])) for i in range(a)]; full = (1 << b) - 1; out = set()
    un = [0] * (1 << a)
    for s in range(1, 1 << a):
        l = s & -s; un[s] = un[s ^ l] | row[l.bit_length() - 1]; t = full & ~un[s]
        if t: out.add(t)
    return [([i for i in range(a) if not row[i] & t], [j for j in range(b) if t >> j & 1]) for t in out]
def value(G, tol=1e-8):
    G = np.asarray(G, bool); a, b = G.shape; n = a + b; m = n - 1
    if (G.sum(0) == 0).any() or (G.sum(1) == 0).any(): return 0., None
    vid = {}; 
    for i in range(m):
        for j in range(i, m): vid[i, j] = len(vid)
    nv = len(vid) + 1; lam = nv - 1; I = []; J = []; V = []; B = []; r = 0
    def w(i, j): return None if max(i, j) == n - 1 else vid[min(i, j), max(i, j)]
    edges = np.argwhere(G)
    for i, j in edges:
        for k, c in ((w(i, i), 1), (w(a + j, a + j), 1), (w(i, a + j), 2)):
            if k is not None: I.append(r); J.append(k); V.append(c)
        I.append(r); J.append(lam); V.append(-1); B.append(0.); r += 1
    cones = [clarabel.ZeroConeT(r)]
    def block(idx, piv, J_):
        nonlocal r
        sg = [1 if i < a else -1 for i in idx]
        for q in range(len(idx)):
            for p in range(q + 1):
                f = 1 if p == q else R2; i, j = idx[p], idx[q]
                T = [(w(i, j), 1)]
                if piv is not None: T += [(w(i, piv), sg[q]), (w(j, piv), sg[p]), (w(piv, piv), sg[p] * sg[q])]
                for k, c in T:
                    if k is not None: I.append(r); J.append(k); V.append(-c * f)
                B.append(-f if J_ and i < a and j < a else 0.); r += 1
        cones.append(clarabel.PSDTriangleConeT(len(idx)))
    block(list(range(m)), None, False)
    for S, T in rects(G): block(S + [a + j for j in T[:-1]], a + T[-1], True)
    A = sp.csc_matrix((V, (I, J)), shape=(r, nv)); q = np.zeros(nv); q[lam] = 1
    s = clarabel.DefaultSettings(); s.verbose = False; s.tol_gap_abs = s.tol_gap_rel = s.tol_feas = tol; s.max_threads = 1
    sol = clarabel.DefaultSolver(sp.csc_matrix((nv, nv)), q, A, np.array(B), cones, s).solve()
    X = np.zeros((a, b)); z = np.array(sol.z)[:len(edges)]
    for (i, j), v in zip(edges, z): X[i, j] = v
    return sol.obj_val, X * np.sign(X.sum() or 1)
def h33():
    P = [(x, y) for x in range(3) for y in range(3)]; L = []
    for d in ((1, 0), (0, 1), (1, 1), (1, 2)):
        for c in range(3): L.append([(d[0] * x + d[1] * y) % 3 == c for x, y in P])
    return np.array(L).T
if __name__ == '__main__':
    G = h33(); t = time.time(); v, X = value(G); print('points-lines (9,12):', v, X[G].min(), X[G].max(), len(rects(G)), round(time.time() - t, 2), 's')
    P = np.kron(np.eye(4), 1 - np.eye(3)).astype(bool); t = time.time(); v, X = value(P); print('lines-lines (12,12):', v, len(rects(P)), round(time.time() - t, 2), 's')
    rng = np.random.default_rng(1)
    for a, b in ((10, 10), (10, 11)):
        for k in range(3):
            G = np.zeros((a, b), bool)
            while (G.sum(1) < 3).any() or (G.sum(0) < 3).any(): i, j = rng.integers(a), rng.integers(b); G[i, j] |= G[i].sum() < 5 and G[:, j].sum() < 5
            t = time.time(); v, X = value(G); print((a, b), int(G.sum()), len(rects(G)), v, round(time.time() - t, 2), 's')
