import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search')
import numpy as np
from pair_intersection import h33, blowup, certified, pair_blocks, proj_rank

NAMES = ["h33", "point-C", "point-B", "B-C", "10_11_29", "11_11_16", "11_11_14"]

def get(name):
    if name == "h33": return h33()
    if name in ("point-C", "point-B", "B-C"): return blowup(name)
    return certified(name)

def all_reals():
    return [get(n) for n in NAMES]

def info(R, tol=1e-9):
    G = R.V.conj().T @ R.V
    adj = (np.abs(G) > tol) & (~np.eye(R.n, dtype=bool))
    return G, adj
