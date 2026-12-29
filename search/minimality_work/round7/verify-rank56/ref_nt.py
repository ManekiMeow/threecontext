"""(1) R56-NT on synthetic models: n_t computed from A's side (dim U_0(A)) and from B's side (dim U_0(B)) must agree.
(2) Test realizations of round3/verify-d20/rlz.py: rank r and n_t of every 10-event context (is any r = 2?)."""
import numpy as np, sys, os
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20'); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
P = lambda Q: Q @ Q.conj().T
def orth(M, tol=1e-9):
    u, s, vh = np.linalg.svd(M, full_matrices=False); return u[:, s > tol]
def null(M, tol=1e-9):
    u, s, vh = np.linalg.svd(M); r = (s > tol).sum(); return vh[r:].conj().T
def nt_of(PX, PY, PZ, PP, E, tol=1e-8):
    Xp = orth(PX - PP); U = Xp @ null(E @ Xp, tol); r = Xp.shape[1] - U.shape[1]
    if U.shape[1] == 0: return r, 0
    U0 = null(PX @ (PY - PZ) @ U, tol); return r, U0.shape[1]

