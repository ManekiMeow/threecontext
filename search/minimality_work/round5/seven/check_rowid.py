"""Check of the general row identity (entry 7) on all test realizations of round3/verify-d20/rlz.py:
for x in context X, Z another context, N = N_Z(x):
   3 c_x (2 - 3 f_Z(x)) = ||P_N g_x||^2 - 4 ||P_N E g_x||^2,
and the compressed operator identity Pi_X (Pi_Z E + E Pi_Z) Pi_X = Pi_X E^2 Pi_X + Pi_X Pi_Z Pi_X - Pi_X/4 - (3/4) P."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
import rlz
Rs = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations()
w1 = w2 = 0.0; cnt = 0
for R in Rs:
    G = R.V.conj().T @ R.V; E = R.E; s = np.sqrt(R.c)
    for X in range(3):
        for Z in range(3):
            if Z == X: continue
            PX, PZ = R.Pi[X], R.Pi[Z]
            lhs = PX @ (PZ @ E + E @ PZ) @ PX
            rhs = PX @ E @ E @ PX + PX @ PZ @ PX - PX / 4 - 0.75 * R.P
            w2 = max(w2, np.abs(lhs - rhs).max())
            for x in R.I[X]:
                if R.c[x] < 1e-12: continue
                N = [z for z in R.I[Z] if abs(G[x, z]) > 1e-9]
                VN = R.V[:, N]; PN = VN @ VN.conj().T
                f = R.c[N].sum()
                g = R.V[:, x]
                l = 3 * R.c[x] * (2 - 3 * f)
                r = np.linalg.norm(PN @ g) ** 2 - 4 * np.linalg.norm(PN @ E @ g) ** 2
                w1 = max(w1, abs(l - r)); cnt += 1
print("realizations:", len(Rs), " (event, context) pairs:", cnt)
print("row identity max error: %.2e   operator identity max error: %.2e" % (w1, w2))
