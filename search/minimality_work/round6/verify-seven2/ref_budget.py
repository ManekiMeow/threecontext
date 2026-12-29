"""Referee check of S2-BUDGET, independent of check_s2.py.  Realizations: the 21 of round3/verify-d20/rlz.py plus random
complex vertex splits and edge blow-ups of them (own code), including probability-0 events.  For every ordered pair (X, Y):
(a) row identity, (b) both cases, (c) three forms of P, (d), (e) both bounds, (f) when |Y| = 10 (own U_x, n_x, xi_x),
and SEV-GD recomputed from scratch."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np, warnings
warnings.filterwarnings("ignore")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import rlz
rng = np.random.default_rng(20261224)

def raw(R):  # (V, ctx, psi) only; everything else is recomputed
    return np.array(R.V, complex), list(R.ctx), np.array(R.psi, complex)
def addsplit(V, ctx, psi, u):
    d, n = V.shape; V = np.vstack([V, np.zeros((1, n))]); e = np.zeros(d + 1, complex); e[-1] = 1
    t = rng.uniform(.3, 1.2); a = np.cos(t) * np.exp(1j * rng.uniform(0, 6)); b = np.sin(t) * np.exp(1j * rng.uniform(0, 6))
    g = V[:, u].copy(); V[:, u] = a * g + b * e
    V = np.column_stack([V, -np.conj(b) * g + np.conj(a) * e]); return V, ctx + [ctx[u]], np.append(psi, 0)
def addblow(V, ctx, psi):
    G = V.conj().T @ V; n = V.shape[1]
    E = [(u, v) for u in range(n) for v in range(n) if ctx[u] < ctx[v] and abs(G[u, v]) > 1e-9]
    u, v = E[rng.integers(len(E))]; d = V.shape[0]
    V = np.vstack([V, np.zeros((1, n))]); e = np.zeros(d + 1, complex); e[-1] = 1; new = []
    for w in (u, v):
        t = rng.uniform(.3, 1.2); a = np.cos(t) * np.exp(1j * rng.uniform(0, 6)); b = np.sin(t) * np.exp(1j * rng.uniform(0, 6))
        g = V[:, w].copy(); V[:, w] = a * g + b * e; new.append(-np.conj(b) * g + np.conj(a) * e)
    return np.column_stack([V] + new), ctx + [ctx[u], ctx[v]], np.append(psi, 0)

Rs = [raw(R) for R in rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations()]
base = len(Rs)
for i in range(base):
    V, c, p = Rs[i]; Rs.append(addsplit(V, c, p, int(rng.integers(V.shape[1]))))
    V, c, p = Rs[i]; Rs.append(addblow(V, c, p))
    V, c, p = addblow(*Rs[i]); Rs.append(addsplit(V, c, p, int(rng.integers(V.shape[1]))))
err = dict(ortho=0, a=0, P=0, M=0, GD=0, f=0); sl = dict(b=9, b0=9, d=9, up=9, low=9, f=9); npos = nzero = n10 = pairs = 0; fmax0 = 0
eqd = 0; tri_total = 0
for V, ctx, psi in Rs:
    ctx = np.array(ctx); d, n = V.shape
    ov = V.conj().T @ psi; ph = np.where(abs(ov) > 1e-12, ov / np.where(abs(ov) > 1e-12, abs(ov), 1), 1); V = V * ph[None, :]
    s = (V.conj().T @ psi).real; s[abs(s) < 1e-12] = 0; c = s ** 2; G = V.conj().T @ V
    I = [np.where(ctx == k)[0] for k in range(3)]; Pi = [V[:, J] @ V[:, J].conj().T for J in I]
    adj = abs(G) > 1e-9
    for k in range(3): err['ortho'] = max(err['ortho'], abs(G[np.ix_(I[k], I[k])] - np.eye(len(I[k]))).max(), abs(c[I[k]].sum() - 1))
    tri = np.einsum('ij,jk,ik->', adj[np.ix_(I[0], I[1])].astype(int), adj[np.ix_(I[1], I[2])].astype(int), adj[np.ix_(I[0], I[2])].astype(int)); tri_total += tri
    P = np.outer(psi, psi.conj()); E = sum(Pi) - 1.5 * np.eye(d) - 1.5 * P
    H = V.conj().T @ E @ V                       # H_yx = <g_y|E g_x>
    for X in range(3):
        for Y in range(3):
            if X == Y: continue
            pairs += 1; A, B = Pi[X], Pi[Y]
            L = A @ (B @ E + E @ B) @ A; Rr = A @ E @ E @ A + A @ B @ A - A / 4 - .75 * P
            err['GD'] = max(err['GD'], abs(L - Rr).max())
            D = {}; M = 0; S = 0; bud = 0; bf = 0
            for x in I[X]:
                N = [y for y in I[Y] if adj[y, x]]; O = [y for y in I[Y] if not adj[y, x]]
                f = c[N].sum(); v = B @ E @ V[:, x]
                D[x] = 2 * (V[:, x].conj() @ v).real - 4 * np.linalg.norm(v) ** 2
                nn = (abs(H[O, x]) ** 2).sum(); S += nn; M += c[x] * f
                err['a'] = max(err['a'], abs(3 * c[x] * (1 - 3 * f) - D[x] - 4 * nn))
                if c[x] > 0:
                    npos += 1; assert f < 1 - 1e-12
                    sl['b'] = min(sl['b'], 2 * c[x] * (1 - 3 * f) / (1 - f) - D[x]); bud += c[x] / (1 - f)
                    if len(I[Y]) == 10:
                        U = sum(1 - 9 * c[y] for y in N); xi = len(N) - 3 - U; bf += c[x] * 6 * xi / (6 - xi)
                        err['f'] = max(err['f'], abs((1 - f) - (6 - xi) / 9)); assert -1e-12 <= U <= 1 + 1e-12
                else: nzero += 1; sl['b0'] = min(sl['b0'], -D[x]); fmax0 = max(fmax0, f)
            Pa = -sum(D.values()); Pb = (4 * np.trace(A @ E @ B @ E) - 2 * np.trace(A @ B @ E)).real
            Pc = -sum(2 * (V[:, y].conj() @ A @ E @ V[:, y]).real - 4 * np.linalg.norm(A @ E @ V[:, y]) ** 2 for y in I[Y])
            err['P'] = max(err['P'], abs(Pa - Pb), abs(Pa - Pc)); err['M'] = max(err['M'], abs(9 * M - 3 - Pa + 4 * S))
            sl['d'] = min(sl['d'], 1.5 + Pa / 4 - bud); sl['up'] = min(sl['up'], (2 + Pa) / (6 + Pa) - M)
            sl['low'] = min(sl['low'], M - 1 / np.trace(A @ B).real); eqd += (1.5 + Pa / 4 - bud) < 1e-10
            if len(I[Y]) == 10: n10 += 1; sl['f'] = min(sl['f'], Pa - bf)
print("%d realizations (%d new), %d ordered pairs, %d events c>0, %d events c=0 (max f there %.3f), pairs with |Y|=10: %d, triangles %d" % (len(Rs), len(Rs) - base, pairs, npos, nzero, fmax0, n10, tri_total))
print("max errors:", {k: float("%.1e" % v) for k, v in err.items()})
print("min slacks:", {k: float("%.2e" % v) for k, v in sl.items()}, "| pairs with equality in (d):", eqd)
