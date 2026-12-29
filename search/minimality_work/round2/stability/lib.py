import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search')
import numpy as np
from pair_intersection import h33, blowup, certified, pair_blocks, proj_rank

def all_examples():
    return [h33(), blowup("point-C"), blowup("point-B"), blowup("B-C"),
            certified("10_11_29"), certified("11_11_16"), certified("11_11_14")]

def adj(R, tol=1e-9):
    G = R.V.conj().T @ R.V
    return np.abs(G) > tol, G

def pairdata(R, X, Y, tol=1e-6):
    """principal-angle data of (S_X - psi, S_Y - psi): kappas, u, v, p, m, cap, sectors"""
    Ak, Al = R.Pi[X] - R.P, R.Pi[Y] - R.P
    wk, Vk = np.linalg.eigh(Ak); Uk = Vk[:, wk > 0.5]
    wl, Vl = np.linalg.eigh(Al); Ul = Vl[:, wl > 0.5]
    Xs, kap, Yh = np.linalg.svd(Uk.conj().T @ Ul)
    u = Uk @ Xs; v = Ul @ Yh.conj().T
    nb = len(kap)
    J = [j for j in range(nb) if tol < kap[j] < 1 - tol]
    capJ = [j for j in range(nb) if kap[j] >= 1 - tol]
    secXJ = [j for j in range(nb) if kap[j] <= tol] + list(range(nb, Uk.shape[1]))
    secYJ = [j for j in range(nb) if kap[j] <= tol] + list(range(nb, Ul.shape[1]))
    d = dict(kap=kap[J], u=u[:, J], v=v[:, J], cap=u[:, capJ],
             secX=u[:, [j for j in secXJ if j < u.shape[1]]], secY=v[:, [j for j in secYJ if j < v.shape[1]]])
    k = kap[J]
    d['p'] = (d['u'] + d['v']) / np.sqrt(2 * (1 + k))[None, :]
    d['m'] = (d['u'] - d['v']) / np.sqrt(2 * (1 - k))[None, :]
    d['sigma'] = (k * (1 - k)).sum() - 2
    return d
