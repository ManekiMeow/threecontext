"""Checks for Z9 (round6/d19): Z^W_XY = Y_XY - Y_XW Y_WY = V_X^*(1 - Pi_W) V_Y.
(1) synthetic d = 19 subspace models (three 10-dim subspaces containing psi, generic; random orthonormal bases with
    prescribed positive psi-overlaps; no GHZ zero pattern): rank Z = 9, Z s_Y = 0, Z^* s_X = 0, adj(Z) = alpha s_Y s_X^T,
    every 9x9 minor nonzero; also GLOBAL-ID form Z^* (I - Y_XW Y_XW^*)^+ Z = I - Y_YW Y_YW^*.
(2) test realizations (rlz.py): K = Y_XW Y_WY vanishes on X-Y edges (triangle-freeness), Z = Y on edges, -K off edges;
    rank Z and the zero-block bound where d = |W| + 9.
"""
import os, sys, itertools
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
rng = np.random.default_rng(19)

def rand_unitary(n, real=False):
    X = rng.normal(size=(n, n)) + (0 if real else 1j * rng.normal(size=(n, n)))
    Q, R = np.linalg.qr(X); return Q * (np.diag(R) / np.abs(np.diag(R)))[None, :]

def basis_with_overlaps(Xbasis, psi, s, real=False):
    """Xbasis: d x 9 orthonormal basis of X' (perp psi). Return d x 10 orthonormal g with <g_x|psi> = s_x."""
    n = len(s)
    # unitary U (n x n) with first column s: Householder of e0 -> s, then random unitary on the rest
    e0 = np.zeros(n); e0[0] = 1
    v = s - e0; H = np.eye(n) - 2 * np.outer(v, v) / (v @ v) if np.linalg.norm(v) > 1e-12 else np.eye(n)
    R = np.eye(n, dtype=complex); R[1:, 1:] = rand_unitary(n - 1, real)
    U = H @ R          # U[:,0] = s ; columns orthonormal
    E = np.column_stack([psi, Xbasis])   # d x 10 orthonormal, first = psi
    # g_x = sum_k conj? choose g_x = E @ conj(U[x,:]) so that <psi|g_x> = conj(U[x,0])... use rows of U
    G = E @ U.T.conj().T.T  # placeholder, fixed below
    G = E @ U.conj().T      # g_x = sum_k E_k * conj(U[x,k])? -> columns indexed by x: G[:,x] = E @ conj(U[x,:])
    G = (E @ np.conj(U).T)
    return G

def synth(d=19, real=False):
    psi = np.zeros(d, dtype=complex); psi[0] = 1
    Vs, ss = [], []
    for k in range(3):
        X = rng.normal(size=(d, 9)) + (0 if real else 1j * rng.normal(size=(d, 9))); X[0, :] = 0
        Xb, _ = np.linalg.qr(X)
        c = rng.uniform(0.5, 1.5, size=10); c = c / c.sum(); s = np.sqrt(c)
        G = basis_with_overlaps(Xb, psi, s, real)
        # check overlaps
        ov = G.conj().T @ psi
        assert np.allclose(ov, s, atol=1e-12), (ov[:3], s[:3])
        assert np.allclose(G.conj().T @ G, np.eye(10), atol=1e-12)
        Vs.append(G); ss.append(s)
    return Vs, ss

def minors9(Z):
    n = Z.shape[0]; out = np.zeros((n, n), dtype=complex)
    for a in range(n):
        for b in range(n):
            out[a, b] = np.linalg.det(np.delete(np.delete(Z, a, 0), b, 1))
    return out

def zcheck(VX, VY, VW, sX, sY):
    d = VX.shape[0]
    PW = VW @ VW.conj().T
    Z = VX.conj().T @ (np.eye(d) - PW) @ VY
    YXY = VX.conj().T @ VY; YXW = VX.conj().T @ VW; YWY = VW.conj().T @ VY
    err_def = np.abs(Z - (YXY - YXW @ YWY)).max()
    sv = np.linalg.svd(Z, compute_uv=False)
    m = minors9(Z)
    # adj(Z)^T has entries (+-) minors; adj(Z)[b,a] = (-1)^{a+b} minor(a,b) ; expect adj = alpha * sY sX^T
    adj = np.array([[(-1) ** (a + b) * m[a, b] for a in range(10)] for b in range(10)])
    alpha = adj[0, 0] / (sY[0] * sX[0])
    err_adj = np.abs(adj - alpha * np.outer(sY, sX)).max() / max(abs(alpha), 1e-300)
    MX = np.eye(10) - YXW @ YXW.conj().T; MY = np.eye(10) - YWY.conj().T @ YWY
    err_gid = np.abs(Z.conj().T @ np.linalg.pinv(MX, rcond=1e-10) @ Z - MY).max()
    return dict(err_def=err_def, sv9=sv[8], sv10=sv[9], Zs=np.abs(Z @ sY).max(), Zts=np.abs(Z.conj().T @ sX).max(),
                minmin=np.abs(m).min(), err_adj=err_adj, err_gid=err_gid)

if __name__ == "__main__":
    print("(1) synthetic d = 19 models (no GHZ structure)")
    worst = {}
    for t in range(12):
        Vs, ss = synth(19, real=(t % 3 == 0))
        for (x, y, w) in itertools.permutations(range(3)):
            r = zcheck(Vs[x], Vs[y], Vs[w], ss[x], ss[y])
            for k, v in r.items():
                if k in ("sv9", "minmin"):
                    worst[k] = min(worst.get(k, 1e9), v)
                else:
                    worst[k] = max(worst.get(k, 0), v)
    print("  worst over 12 models x 6 orientations:", {k: float("%.3g" % v) for k, v in worst.items()})
    print("  (expect err_def, sv10, Zs, Zts, err_adj, err_gid ~ 1e-14; sv9 > 0; minmin > 0)")
    print("(1b) control: d = 20 synthetic (three 10-dim subspaces in C^20): rank Z generically 9 but GLOBAL-ID fails")
    Vs, ss = synth(20)
    r = zcheck(Vs[0], Vs[1], Vs[2], ss[0], ss[1]); print("  ", {k: float("%.3g" % v) for k, v in r.items()})
