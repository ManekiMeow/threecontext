"""seven3: check of SEV3-ZB on all test realizations.  For contexts W != X, third context Z, z in Z with c_z > 0,
P = N_W(z), Q = N_X(z), V = 2O - 2 s_W s_X^T (O = Gram block W x X), y = s_Q/|s_Q| (supported on Q):
 (i)   O[P, Q] = 0 (triangle-freeness), O s_X = s_W, O^* s_W = s_X;
 (ii)  V^* V = I - s_X s_X^T + 4 Y^X_W   with Y^X_W = O^*O - I/4 - (3/4) s_X s_X^T;
 (iii) 1 - c(Q) + 4 y^* Y^X_W y - 4 c(P) c(Q) = |(V y) restricted to W - P|^2 >= 0  (the ZB inequality)."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
e1 = e2 = e3 = e4 = 0.; mins = 9.; cnt = 0; tightest = []
for R in base_realizations() + extra_realizations() + split_realizations():
    R = fix_phases(R); G = R.V.conj().T @ R.V
    for w in range(3):
        for x in range(3):
            if x == w: continue
            zc = 3 - w - x; W = list(R.I[w]); X = list(R.I[x])
            sW = np.sqrt(R.c[W]); sX = np.sqrt(R.c[X]); O = G[np.ix_(W, X)]
            e1 = max(e1, np.abs(O @ sX - sW).max(), np.abs(O.conj().T @ sW - sX).max())
            V = 2 * O - 2 * np.outer(sW, sX)
            Y = O.conj().T @ O - np.eye(len(X)) / 4 - .75 * np.outer(sX, sX)
            e2 = max(e2, np.abs(V.conj().T @ V - (np.eye(len(X)) - np.outer(sX, sX) + 4 * Y)).max())
            for z in R.I[zc]:
                if R.c[z] < 1e-12: continue
                P = [i for i, a in enumerate(W) if abs(G[a, z]) > 1e-9]; Q = [j for j, b in enumerate(X) if abs(G[b, z]) > 1e-9]
                if not P or not Q: continue
                e3 = max(e3, np.abs(O[np.ix_(P, Q)]).max())
                cP = (sW[P] ** 2).sum(); cQ = (sX[Q] ** 2).sum()
                y = np.zeros(len(X)); y[Q] = sX[Q] / np.sqrt(cQ)
                lhs = 1 - cQ + 4 * (y @ Y @ y).real - 4 * cP * cQ
                rest = [i for i in range(len(W)) if i not in P]
                e4 = max(e4, abs(lhs - (np.abs((V @ y)[rest]) ** 2).sum())); mins = min(mins, lhs); cnt += 1
                tightest.append((round(lhs, 4), round(4 * cP * cQ, 4), round(cQ, 4), round(4 * (y @ Y @ y).real, 4), R.name[:30]))
print("checked (W, X, z) triples:", cnt)
print("max |O s_X - s_W|, |O^* s_W - s_X| = %.1e;  max |V^*V - (I - s s^T + 4Y)| = %.1e" % (e1, e2))
print("max |O[N_W(z), N_X(z)]| = %.1e  (triangle-freeness)" % e3)
print("max |ZB slack - |(Vy)_{W-P}|^2| = %.1e;  min ZB slack = %.4f (>= 0)" % (e4, mins))
print("tightest (slack, 4c(P)c(Q), c(Q), 4y*Yy, realization):")
for t in sorted(tightest)[:6]: print("  ", t)
