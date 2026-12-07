"""Search for extremal realizations (n = 2d - 7) in the normal form with the binary edge condition.

In the normal form of Proposition 83 an extremal realization is three orthogonal matrices V_k (contexts), and by the
edge formula every cross Gram entry G_xy must be either 0 (non-edge) or exactly K_xy = 3 sqrt(c_x c_y) + <Qx|Q_kl|Qy>
(edge).  The search minimises  sum |G|^2 |G - K|^2  plus an orthogonality penalty (lam = 1, 10, 100) by L-BFGS from
random orthogonal starts, and reports the support of G (|G| > 1e-4), its triangles and the probability range.
A run with f ~ 1e-21, no triangles and orthogonality error ~ 1e-15 is an exact extremal GHZ realization.

Calibration and results (RESULTS.md §1.2, exclusions/02-projection-bound.md, "Numerical evidence on (11,11,11)"):
see search/extremal_binary.log.

usage: python3 search/extremal_binary.py x y z starts seed     (sector dimensions; about 45 s per start for d = 20)
"""
import sys
import numpy as np
from scipy.optimize import minimize
PAIRS = ((0, 1), (0, 2), (1, 2))

def ambient(x, y, z):
    sec = {(0, 1): x, (0, 2): y, (1, 2): z}
    d = 17 + x + y + z
    off, base = {}, 17
    for kl, m in sec.items():
        off[kl] = list(range(base, base + m)); base += m
    tr = [np.array([1.0, 0.0]), np.array([-0.5, np.sqrt(3) / 2]), np.array([-0.5, -np.sqrt(3) / 2])]
    Phi = []
    for k in range(3):
        cols = []
        e = np.zeros(d); e[0] = 1; cols.append(e)
        for j in range(8):
            e = np.zeros(d); e[1 + 2 * j:3 + 2 * j] = tr[k]; cols.append(e)
        for kl in PAIRS:
            if k in kl:
                for i in off[kl]:
                    e = np.zeros(d); e[i] = 1; cols.append(e)
        Phi.append(np.array(cols).T)
    psi = np.zeros(d); psi[0] = 1
    Mx, Cx = {}, {}
    for (k, l) in PAIRS:
        Qkl = np.zeros((d, d))
        for i in off[(k, l)]:
            Qkl[i, i] = 1
        Mx[k, l] = Phi[k].T @ Phi[l]
        Cx[k, l] = Phi[k].T @ (3 * np.outer(psi, psi) + Qkl) @ Phi[l]
    return [P.shape[1] for P in Phi], Mx, Cx

def unpack(v, sizes):
    out, p = [], 0
    for s in sizes:
        out.append(v[p:p + s * s].reshape(s, s)); p += s * s
    return out

def obj(v, sizes, Mx, Cx, lam):
    V = unpack(v, sizes); g = [np.zeros_like(X) for X in V]; f = 0.0
    for (k, l) in PAIRS:
        G = V[k].T @ Mx[k, l] @ V[l]; K = V[k].T @ Cx[k, l] @ V[l]; D = G - K
        f += np.sum(G * G * D * D)
        HG = 2 * G * D * D + 2 * D * G * G; HK = -2 * D * G * G
        g[k] += Mx[k, l] @ V[l] @ HG.T + Cx[k, l] @ V[l] @ HK.T
        g[l] += Mx[k, l].T @ V[k] @ HG + Cx[k, l].T @ V[k] @ HK
    for k, X in enumerate(V):
        R = X.T @ X - np.eye(len(X)); f += lam * np.sum(R * R); g[k] += lam * 4 * X @ R
    return f, np.concatenate([t.ravel() for t in g])

def run(xyz, starts, seed):
    sizes, Mx, Cx = ambient(*xyz)
    rng = np.random.default_rng(seed)
    for s in range(starts):
        v = np.concatenate([np.linalg.qr(rng.normal(size=(m, m)))[0].ravel() for m in sizes])
        for lam in (1.0, 10.0, 100.0):
            r = minimize(obj, v, args=(sizes, Mx, Cx, lam), jac=True, method="L-BFGS-B",
                         options=dict(maxiter=20000, maxfun=40000, ftol=1e-22, gtol=1e-14)); v = r.x
        V = unpack(v, sizes)
        S = {}
        for (k, l) in PAIRS:
            G = V[k].T @ Mx[k, l] @ V[l]; S[k, l] = np.abs(G) > 1e-4
        tri = int(np.sum((S[0, 1].astype(int) @ S[1, 2].astype(int)) * S[0, 2]))
        orth = max(np.abs(X.T @ X - np.eye(len(X))).max() for X in V)
        c = np.concatenate([X[0] ** 2 for X in V])
        print(f"  {xyz} start {s}: f = {r.fun:.1e}, edges {sum(int(m.sum()) for m in S.values())}, triangles {tri}, "
              f"orth {orth:.0e}, c in [{c.min():.4f}, {c.max():.4f}]", flush=True)

if __name__ == "__main__":
    run(tuple(int(t) for t in sys.argv[1:4]), int(sys.argv[4]), int(sys.argv[5]))
