"""Guidance only: tail principal cosines and signs of H for generic rank-two seven-plane models (n = dim R, k = dim C_R)."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from synth_rk2 import build_general, orth, projm
rng = np.random.default_rng(5)
def tailcos(Q1, Q2):
    return np.sort(np.linalg.svd(Q1.conj().T @ Q2, compute_uv=False))
stats = []
for trial in range(int(sys.argv[1]) if len(sys.argv) > 1 else 30):
    n, k = [(4, 2), (5, 2), (6, 2), (5, 3), (6, 4)][trial % 5]
    M = build_general(n, k, rng, real=(trial % 2 == 0))
    Rb = M['Rb']; PR = Rb @ Rb.conj().T
    def tail(S):
        return orth(PR @ S)
    A, B, C = tail(M['SA']), tail(M['SB']), tail(M['SC'])
    cAB, cAC, cBC = tailcos(A, B), tailcos(A, C), tailcos(B, C)
    sig = lambda c: "".join("+" if x > 0.5 else "-" for x in c[-2:])
    E = M['E']
    def TT(X, Y_, Z_):
        T = projm(X) @ projm(Y_) @ projm(Z_) @ projm(X); H = X.conj().T @ (T + T.conj().T) @ X
        return np.linalg.eigvalsh((H + H.conj().T) / 2)
    print("n=%d k=%d  AB %s %s  AC %s %s  BC %s %s   T+T*(A) %s" % (n, k, np.round(cAB[-2:], 3), sig(cAB),
          np.round(cAC[-2:], 3), sig(cAC), np.round(cBC[-2:], 3), sig(cBC), np.round(TT(A, B, C), 3)))
