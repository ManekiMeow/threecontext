"""Complex version of extremal_binary.py: unitary bases, penalty sum |G|^2 |G - K|^2 (Wirtinger gradients).

usage: python3 search/extremal_binary_complex.py x y z starts seed   (log: search/extremal_binary_complex.log)
Results: (0,0,3) finds H33 in 3 of 20 starts; (1,1,1) finds nothing in 40 starts.
"""
import os
import sys
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from extremal_binary import ambient, PAIRS  # noqa: E402

def unpack(v, sizes):
    out, p = [], 0
    for s in sizes:
        out.append(v[p:p + s * s].reshape(s, s) + 1j * v[p + s * s:p + 2 * s * s].reshape(s, s)); p += 2 * s * s
    return out

def pack(gs):
    return np.concatenate([np.concatenate([g.real.ravel(), g.imag.ravel()]) for g in gs])

def obj(v, sizes, Mx, Cx, lam):
    V = unpack(v, sizes); g = [np.zeros_like(X) for X in V]; f = 0.0
    for (k, l) in PAIRS:
        G = V[k].conj().T @ Mx[k, l] @ V[l]; K = V[k].conj().T @ Cx[k, l] @ V[l]; D = G - K
        aG, aD = np.abs(G) ** 2, np.abs(D) ** 2
        f += np.sum(aG * aD)
        HG = G * aD + D * aG; HK = -D * aG
        g[k] += 2 * (Mx[k, l] @ V[l] @ HG.conj().T + Cx[k, l] @ V[l] @ HK.conj().T)
        g[l] += 2 * (Mx[k, l].T @ V[k] @ HG + Cx[k, l].T @ V[k] @ HK)
    for k, X in enumerate(V):
        R = X.conj().T @ X - np.eye(len(X)); f += lam * np.sum(np.abs(R) ** 2); g[k] += 4 * lam * X @ R
    return f, pack(g)

def run(xyz, starts, seed):
    sizes, Mx, Cx = ambient(*xyz)
    rng = np.random.default_rng(seed)
    for s in range(starts):
        V0 = []
        for m in sizes:
            Z = rng.normal(size=(m, m)) + 1j * rng.normal(size=(m, m)); V0.append(np.linalg.qr(Z)[0])
        v = pack(V0)
        for lam in (1.0, 10.0, 100.0):
            r = minimize(obj, v, args=(sizes, Mx, Cx, lam), jac=True, method="L-BFGS-B",
                         options=dict(maxiter=20000, maxfun=40000, ftol=1e-22, gtol=1e-14)); v = r.x
        V = unpack(v, sizes)
        S = {kl: np.abs(V[kl[0]].conj().T @ Mx[kl] @ V[kl[1]]) > 1e-4 for kl in PAIRS}
        tri = int(np.sum((S[0, 1].astype(int) @ S[1, 2].astype(int)) * S[0, 2]))
        orth = max(np.abs(X.conj().T @ X - np.eye(len(X))).max() for X in V)
        c = np.concatenate([np.abs(X[0]) ** 2 for X in V])
        print(f"  {xyz} start {s}: f = {r.fun:.1e}, edges {sum(int(m.sum()) for m in S.values())}, triangles {tri}, "
              f"orth {orth:.0e}, c in [{c.min():.4f}, {c.max():.4f}]", flush=True)

if __name__ == "__main__":
    run(tuple(int(t) for t in sys.argv[1:4]), int(sys.argv[4]), int(sys.argv[5]))
