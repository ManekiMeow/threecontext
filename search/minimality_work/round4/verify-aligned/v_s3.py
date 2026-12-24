"""(S3) on genuine boundary realizations: X^(Y) = Pi_Y Pi_Z Pi_A Pi_Y in the Y-basis vs P - sum q_j v_j v_j^*,
X^(Z) = Pi_Z Pi_A Pi_Y Pi_Z in the Z-basis vs P - sum q_j m_j m_j^* (kappa in (0,1) blocks), diagonal = 0 ((L)),
the POS-type identity <w|Q^(Y)|w> = 2 s s' Re X^(Y), and Re X >= 0; pairs with Re X = 0 must have equal A-neighbourhoods
or w in ker Q (boundary).  Also Lemma 1.1 (4|E g|^2 = 1 - 9c) for every event of every realization."""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations
def orth(V, tol=1e-10):
    U, s, Wh = np.linalg.svd(V, full_matrices=False); return U[:, s > tol]
worstL = 0
for R in base_realizations() + extra_realizations() + split_realizations():
    Pk = [orth(R.V[:, I]) for I in R.I]; Pk = [Q @ Q.conj().T for Q in Pk]
    P = np.outer(R.psi, R.psi.conj()); E = sum(Pk) - 1.5 * np.eye(R.D) - 1.5 * P
    worstL = max(worstL, max(abs(4 * np.linalg.norm(E @ R.V[:, x]) ** 2 - (1 - 9 * R.c[x])) for x in range(R.V.shape[1])))
    for ka in range(3):
        if len(R.I[ka]) != 10: continue
        for ky in range(3):
            if ky == ka: continue
            kz = 3 - ka - ky
            G = R.V.conj().T @ R.V; adj = np.abs(G) > 1e-9
            psi = R.psi; IA, IY, IZ = R.I[ka], R.I[ky], R.I[kz]
            Wp = np.eye(R.D) - P
            Ap = orth(Wp @ R.V[:, IA]); Yp = orth(Wp @ R.V[:, IY])
            U, kap, Vh = np.linalg.svd(Ap.conj().T @ Yp)
            out = []
            vs = []; ms = []; qs = []
            for j in range(len(kap)):
                if 1e-9 < kap[j] < 1 - 1e-9:
                    u = Ap @ U[:, j]; v = Yp @ Vh.conj().T[:, j]; ph = np.vdot(u, v); v = v * (abs(ph) / ph)
                    vs.append(v); ms.append((u - v) / np.sqrt(2 * (1 - kap[j]))); qs.append(kap[j] * (1 - kap[j]) / 2)
            PA, PY, PZ = Pk[ka], Pk[ky], Pk[kz]
            for (I, XOP, basisvecs, name) in ((IY, PY @ PZ @ PA @ PY, vs, 'Y'), (IZ, PZ @ PA @ PY @ PZ, ms, 'Z')):
                V = R.V[:, I]; s = np.real(V.conj().T @ psi)
                X = V.conj().T @ XOP @ V
                Qop = sum(qq * np.outer(b, b.conj()) for qq, b in zip(qs, basisvecs))
                Xth = V.conj().T @ (P - Qop) @ V
                Qm = V.conj().T @ Qop @ V
                eX = np.abs(X - Xth).max(); ed = np.abs(np.diag(X)).max()
                epos = 0; mn = 9; zer = []
                for i in range(len(I)):
                    for k in range(len(I)):
                        if i == k or s[i] < 1e-9 or s[k] < 1e-9: continue
                        w = np.zeros(len(I), complex); w[i] = s[k]; w[k] = -s[i]
                        epos = max(epos, abs(np.vdot(w, Qm @ w).real - 2 * s[i] * s[k] * X[i, k].real)); mn = min(mn, X[i, k].real)
                        if abs(X[i, k]) < 1e-9 and i < k:
                            NAi = frozenset(a for a in IA if adj[I[i], a]); NAk = frozenset(a for a in IA if adj[I[k], a])
                            zer.append(NAi == NAk)
                out.append("%s: |X-(P-Q)| %.0e diag %.0e POSid %.0e minRe %.1e zeros %d (equal A-nbhd %d)" % (name, eX, ed, epos, mn, len(zer), sum(zer)))
            print("%-34s A%dY%dZ%d  " % (R.name[:34], ka, ky, kz) + " | ".join(out))
print("Lemma 1.1 worst error over all events of all 21 realizations: %.1e" % worstL)
