import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search')
import numpy as np
from pair_intersection import h33, blowup, certified, pair_blocks, proj_rank

def all_reals():
    out = [h33(), blowup("point-C"), blowup("point-B"), blowup("B-C")]
    for t in ["10_11_29", "11_11_16", "11_11_14"]:
        out.append(certified(t))
    return out

def info(R):
    """basic objects: Gram G, adjacency (tol), contexts"""
    G = R.V.conj().T @ R.V
    adj = (np.abs(G) > 1e-9) & (~np.eye(R.n, dtype=bool))
    return G, adj

def Emat(R):
    return R.E
