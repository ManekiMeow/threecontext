"""Is the (a,b) pattern strictly feasible?  max t: Y_R >= t (all rectangles), M - sum Y >= t off span(1_A,1_B), (M - sum Y) 1_A = 0 exactly.
t > 0 means an open set of solutions of linear equations, so exact rational solutions exist."""
import json, sys, numpy as np, scipy.sparse as sp, clarabel, time
from pair import rects, R2
G = np.array(json.load(open(sys.argv[1]))['G'], bool); a, b = G.shape; n = a + b; t0 = time.time()
edges = [tuple(e) for e in np.argwhere(G)]; ne = len(edges); RR = rects(G)
bas = []
for S, T in RR:
    idx = S + [a + j for j in T]; u = np.array([1.] * len(S) + [-1.] * len(T)); q = np.linalg.svd(u[None])[2][1:]          # orthonormal basis of u-perp
    N = np.zeros((n, len(idx) - 1)); N[idx] = q.T; bas.append(N)
off = [ne]
for N in bas: L = N.shape[1]; off.append(off[-1] + L * (L + 1) // 2)
nv = off[-1] + 1; tv = nv - 1
one = np.r_[np.ones(a), np.zeros(b)]; two = 1 - one; C = np.linalg.svd(np.array([one, two]))[2][2:].T                   # complement of span(1_A, 1_B)
ti, tj = np.triu_indices(n - 2); order = np.lexsort((ti, tj)); ti, tj = ti[order], tj[order]; sc = np.where(ti == tj, 1, R2)
cols_eq = np.zeros((n + 1, nv)); cols_psd = np.zeros((len(ti), nv))
def add(col, D):                                    # D = contribution of this variable to M - sum Y
    cols_eq[:n, col] = D @ one; K = C.T @ D @ C; cols_psd[:, col] = K[ti, tj] * sc
for e, (i, j) in enumerate(edges):
    w = np.zeros(n); w[i] = w[a + j] = 1; add(e, np.outer(w, w)); cols_eq[n, e] = 1
for k, N in enumerate(bas):
    L = N.shape[1]; c = off[k]
    for q in range(L):
        for p in range(q + 1):
            D = np.outer(N[:, p], N[:, q]); D = D if p == q else (D + D.T) / R2; add(c, -D); c += 1
rhs = np.zeros(n + 1); rhs[n] = 1; U, s, Vt = np.linalg.svd(cols_eq, full_matrices=False); keep = s > 1e-9; Eq = Vt[keep]; er = (U[:, keep].T @ rhs) / s[keep]
A = [sp.csc_matrix(Eq)]; B = [er]; cones = [clarabel.ZeroConeT(int(keep.sum()))]
P = -cols_psd; P[:, tv] = (ti == tj); A.append(sp.csc_matrix(P)); B.append(np.zeros(len(ti))); cones.append(clarabel.PSDTriangleConeT(n - 2))
for k, N in enumerate(bas):
    L = N.shape[1]; m = L * (L + 1) // 2; Q = sp.lil_matrix((m, nv)); c = 0
    for q in range(L):
        for p in range(q + 1):
            Q[c, off[k] + c] = -1
            if p == q: Q[c, tv] = 1
            c += 1
    A.append(Q.tocsc()); B.append(np.zeros(m)); cones.append(clarabel.PSDTriangleConeT(L))
q = np.zeros(nv); q[tv] = -1; st = clarabel.DefaultSettings(); st.verbose = False; st.max_threads = 1
sol = clarabel.DefaultSolver(sp.csc_matrix((nv, nv)), q, sp.vstack(A).tocsc(), np.concatenate(B), cones, st).solve(); x = np.array(sol.x)
print((a, b), sol.status, 't =', x[tv], 'equation residual', abs(cols_eq @ x - rhs).max(), 'rectangles', len(RR), round(time.time() - t0), 's')
