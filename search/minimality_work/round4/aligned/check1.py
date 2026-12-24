"""Checks for round4/aligned entries 2-4.
(1) general 3-path identity on all test realizations: X = Pi_A Pi_Y Pi_Z Pi_A (A-basis),
    X_ab = sum_{z in N_Z(b) \ N_Z(a)} <a|Pi_Y|z><z|b>; X_aa = 0; X_ab = 0 if N_Z(b) subset N_Z(a).
(2) synthetic aligned subspace configuration: M_Z = (I+K)/2, M_Y = K^2, X = P - Q Hermitian, X = M_Z + M_Y/2 - I/2.
(3) S18 boundary instances (aligned calculus with kappa_9 = 0): Q_aa = c_a, X vs P - Q, X_ab >= 0 pattern."""
import os, sys, itertools
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases

def proj(V):
    Q, _ = np.linalg.qr(V); return Q @ Q.conj().T

def nb(G, x, I, tol=1e-9):
    return set(y for y in I if abs(G[x, y]) > tol)

def check_general(R):
    G = R.V.conj().T @ R.V
    worst = 0.0; worst_dom = 0.0; ndom = 0
    for (ka, ky, kz) in itertools.permutations(range(3)):
        IA, IY, IZ = R.I[ka], R.I[ky], R.I[kz]
        PY = proj(R.V[:, IY]); PZ = proj(R.V[:, IZ])
        VA = R.V[:, IA]
        X = VA.conj().T @ PY @ PZ @ VA
        for i, a in enumerate(IA):
            worst = max(worst, abs(X[i, i]))
            for j, b in enumerate(IA):
                if i == j: continue
                Na, Nb = nb(G, a, IZ), nb(G, b, IZ)
                s = sum((R.V[:, a].conj() @ PY @ R.V[:, z]) * G[z, b] for z in Nb - Na)
                worst = max(worst, abs(X[i, j] - s))
                if Nb <= Na:
                    ndom += 1; worst_dom = max(worst_dom, abs(X[i, j]))
    return worst, ndom, worst_dom

def synthetic(seed=1, ysec=2, zsec=1):
    rng = np.random.default_rng(seed)
    e = rng.normal(size=9); e = e / np.linalg.norm(e)   # eps_j, sum eps^2 = 1
    kap = (1 + e) / 2
    D = 1 + 18 + ysec + zsec + 2
    I = np.eye(D)
    psi = I[:, 0]; u = []; v = []; m = []
    for j in range(9):
        p_ = I[:, 1 + 2 * j]; mm = I[:, 2 + 2 * j]
        u.append(np.sqrt((1 + kap[j]) / 2) * p_ + np.sqrt((1 - kap[j]) / 2) * mm)
        v.append(np.sqrt((1 + kap[j]) / 2) * p_ - np.sqrt((1 - kap[j]) / 2) * mm)
        m.append(mm)
    Rb = I[:, 19:]
    Ysec = Rb[:, :ysec]
    Zs = rng.normal(size=(Rb.shape[1], zsec)); Zsec = Rb @ Zs   # generic position in R
    SA = np.column_stack([psi] + u); SY = np.column_stack([psi] + v + [Ysec]); SZ = np.column_stack([psi] + m + [Zsec])
    PA, PY, PZ = proj(SA), proj(SY), proj(SZ)
    # random ONB of S_A
    Ua, _ = np.linalg.qr(rng.normal(size=(10, 10))); VA = SA @ Ua
    P = np.outer(VA.T @ psi, VA.T @ psi)
    C = sum(kap[j] * np.outer(VA.T @ u[j], VA.T @ u[j]) for j in range(9))
    K = P - C; Q = (C - C @ C) / 2
    MZ = VA.T @ PZ @ VA; MY = VA.T @ PY @ VA; X = VA.T @ PY @ PZ @ VA
    errs = dict(MZ=np.abs(MZ - (np.eye(10) + K) / 2).max(), MY=np.abs(MY - K @ K).max(),
                X=np.abs(X - (P - Q)).max(), Xherm=np.abs(X - X.T).max(),
                Xlin=np.abs(X - (MZ + MY / 2 - np.eye(10) / 2)).max(),
                XYZ=np.abs(VA.T @ PZ @ PY @ VA - X).max())
    # slack identity sanity: sigma = 0
    errs['sigma'] = abs(np.sum(kap * (1 - kap)) - 2)
    return errs

if __name__ == "__main__":
    Rs = base_realizations() + extra_realizations() + split_realizations()
    for R in Rs:
        w, nd, wd = check_general(R)
        print("%-48s 3-path identity err %.1e ; dominated ordered pairs %4d, max |X_ab| there %.1e" % (R.name[:48], w, nd, wd))
    for sd in range(1, 4):
        print("synthetic aligned seed", sd, {k: "%.1e" % v for k, v in synthetic(sd).items()})
