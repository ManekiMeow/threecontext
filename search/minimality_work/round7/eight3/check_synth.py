"""Operator-level checks on the round-5 synthetic eight-plane subspace models (round5/eightplanes/check_tail.py synth,
d = 20, 21, 22, complex tails; no zero pattern, so only basis-free identities are tested):
 (S1) Pi_A (1 - 2 Pi_X') Pi_X (1 - 2 Pi_X') Pi_A = Pi_A - (1 - omega_X) l l^*      [E8-SIGN (a), N N^*]
 (S2) Pi_A Pi_X Pi_X' Pi_A = P - P_U/8 (Hermitian)                                  [(3P)]
 (S3) Pi_A Pi_X Pi_A = P + P_U/4 + nu_X l l^*;  Pi_A Pi_X h' = nu_X l with h' = 2 Pi_X h  [(R)]
 (S4) the Y-Z overlap matrix of orthonormal bases of S_Y, S_Z (11 x 11) is invertible   [E8-FK]
 (S5) X-side: (1-2Pi_X')... N^*N = Pi_X - P_{X_R} + p p^* with p = Pi_X(2l - 2h)     [E8-SIGN (a), N^*N]"""
import os, sys, io, contextlib
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
sys.path.insert(0, "/home/user/threecontext/search/minimality_work/round5/eightplanes")
with contextlib.redirect_stdout(io.StringIO()):
    import check_tail as ct
ct.rng = np.random.default_rng(11)
W = {}
def rec(k, v):
    v = float(v); o = W.get(k, (-np.inf, 0)); W[k] = (max(o[0], v), o[1] + 1)
minsv = []
for td in (3, 4, 5):
    for rep in range(6):
        d, psi, l, QA, QY, QZ, PYR, PZR = ct.synth(td)
        PA, PY, PZ = QA @ QA.conj().T, QY @ QY.conj().T, QZ @ QZ.conj().T
        P = np.outer(psi, psi.conj()); I = np.eye(d); E = PA + PY + PZ - 1.5 * I - 1.5 * P
        h = E @ l; PU = PA - P - np.outer(l, l.conj())
        for (PX, PW, PXR) in ((PY, PZ, PYR), (PZ, PY, PZR)):
            nu = np.linalg.norm(PX @ l) ** 2; v2 = 2 * PX @ h; om = np.linalg.norm(v2) ** 2
            S1 = PA @ (I - 2 * PW) @ PX @ (I - 2 * PW) @ PA - (PA - (1 - om) * np.outer(l, l.conj()))
            rec("(S1) N N^* operator identity", abs(S1).max())
            rec("(S2) Pi_A Pi_X Pi_X' Pi_A = P - P_U/8", abs(PA @ PX @ PW @ PA - (P - PU / 8)).max())
            rec("(S3) Pi_A Pi_X Pi_A", abs(PA @ PX @ PA - (P + PU / 4 + nu * np.outer(l, l.conj()))).max())
            rec("(S3) Pi_A 2Pi_X h = nu l", abs(PA @ v2 - nu * l).max())
            p = PX @ (2 * l - 2 * h)
            S5 = PX @ (I - 2 * PW) @ PA @ (I - 2 * PW) @ PX - (PX - PXR + np.outer(p, p.conj()))
            rec("(S5) N^* N operator identity", abs(S5).max())
            rec("(S5) |p|^2 = omega", abs(np.linalg.norm(p) ** 2 - om))
        GYZ = QY.conj().T @ QZ; sv = np.linalg.svd(GYZ, compute_uv=False); minsv.append(sv.min())
print("synthetic models:", len(minsv), " smallest singular value of G_YZ over models: %.3e" % min(minsv))
for k, v in W.items(): print("  %-45s max %.2e (%d)" % (k, v[0], v[1]))
