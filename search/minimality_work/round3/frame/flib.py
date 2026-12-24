"""Shared helpers for the FRAME direction (round 3).  Small, fast, numpy only."""
import os, sys, itertools
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search')
import numpy as np
from pair_intersection import h33, blowup, certified

NAMES = ["H33", "point-C", "point-B", "B-C", "10_11_29", "11_11_16", "11_11_14"]


def load(name):
    if name == "H33": return h33()
    if name in ("point-C", "point-B", "B-C"): return blowup(name)
    return certified(name)


def all_examples():
    return [(nm, load(nm)) for nm in NAMES]


def gram(R):
    return R.V.conj().T @ R.V


def adjacency(R, tol=1e-9):
    G = gram(R); A = np.abs(G) > tol; np.fill_diagonal(A, False); return A, G


def principal(R, X, Y, tol=1e-7):
    """Two-subspace data of (S_X - psi, S_Y - psi): kappa (blocks), u, v, p, m, cap, sector of X, sector of Y."""
    Ak, Al = R.Pi[X] - R.P, R.Pi[Y] - R.P
    wk, Vk = np.linalg.eigh(Ak); Uk = Vk[:, wk > 0.5]
    wl, Vl = np.linalg.eigh(Al); Ul = Vl[:, wl > 0.5]
    Xs, kap, Yh = np.linalg.svd(Uk.conj().T @ Ul)
    u = Uk @ Xs; v = Ul @ Yh.conj().T
    nb = len(kap)
    J = [j for j in range(nb) if tol < kap[j] < 1 - tol]
    capJ = [j for j in range(nb) if kap[j] >= 1 - tol]
    zeroJ = [j for j in range(nb) if kap[j] <= tol]
    secX = u[:, zeroJ + list(range(nb, Uk.shape[1]))] if Uk.shape[1] > nb or zeroJ else u[:, []]
    secY = v[:, zeroJ + list(range(nb, Ul.shape[1]))] if Ul.shape[1] > nb or zeroJ else v[:, []]
    k = kap[J]
    d = dict(kap=k, u=u[:, J], v=v[:, J], cap=u[:, capJ], secX=secX, secY=secY)
    d['p'] = (d['u'] + d['v']) / np.sqrt(2 * (1 + k))[None, :]
    d['m'] = (d['u'] - d['v']) / np.sqrt(2 * (1 - k))[None, :]
    d['sigma'] = (k * (1 - k)).sum() - 2
    return d


def frame(R, a):
    """General frame of context a (10 events): returns idx, s, y (columns y_a = (3 s_a, 2 E g_a)), Omega."""
    I = R.I[a]; V = R.V[:, I]; s = np.real(V.conj().T @ R.psi)
    y = np.vstack([3 * s[None, :], 2 * R.E @ V])
    Om = 4 * R.E @ R.Pi[a] @ R.E
    return I, s, y, Om
