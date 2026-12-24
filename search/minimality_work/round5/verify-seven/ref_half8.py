"""Referee: event-level instances of SEV-HALF8 among the 21 test realizations.  For every ordered pair (X, Y) of contexts
with |X|, |Y| >= 10 (positive events only) and S_X cap S_Y = C psi, count the principal cosines 1/2 of (X', Y'); if the
multiplicity is >= |X| - 2, check (T2) with one line, D_Y^X disconnected, and a cross-degree >= 4."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import warnings; warnings.filterwarnings("ignore")
import numpy as np
import rlz
Rs = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations()
def comps(n, D):
    seen = [-1] * n; c = 0
    for s in range(n):
        if seen[s] >= 0: continue
        st = [s]; seen[s] = c
        while st:
            u = st.pop()
            for v in range(n):
                if D[u, v] and seen[v] < 0: seen[v] = c; st.append(v)
        c += 1
    return c
ninst = 0
for R in Rs:
    G = R.V.conj().T @ R.V
    for X in range(3):
        for Y in range(3):
            if X == Y: continue
            IX = [i for i in R.I[X] if R.c[i] > 1e-12]; IY = [i for i in R.I[Y] if R.c[i] > 1e-12]
            if len(IX) < 10 or len(IY) < 10: continue
            QX = np.linalg.qr(R.V[:, R.I[X]])[0]; QY = np.linalg.qr(R.V[:, R.I[Y]])[0]
            cs = np.linalg.svd(QX.conj().T @ QY, compute_uv=False)
            k = int(np.sum(cs > 1 - 1e-9))
            if k != 1: continue
            # cosines of X', Y': drop the single cosine 1 (psi)
            csp = np.sort(cs)[::-1][1:]
            mult = int(np.sum(np.abs(csp - 0.5) < 1e-8))
            nX = len(R.I[X])
            if mult < nX - 2: continue
            ninst += 1
            # (T2) one-line check
            PX, PY, P = R.Pi[X], R.Pi[Y], R.P
            Mx = PX @ PY @ PX - P
            w, U = np.linalg.eigh(Mx)
            # eigenvectors in X' : eigenvalues 1/4 (mult >= nX-2) and nu
            idx = [i for i in range(len(w)) if abs(w[i]) > 1e-12 or True]
            VXp = QX @ np.linalg.qr(np.eye(QX.shape[1]) - (QX.conj().T @ R.psi)[:, None] @ (R.psi.conj() @ QX)[None, :])[0][:, :nX - 1]
            Xc = VXp.conj().T @ PY @ VXp; ev, EV = np.linalg.eigh(Xc)
            off = [i for i in range(len(ev)) if abs(ev[i] - 0.25) > 1e-8]
            if len(off) == 0: j = 0; nu = 0.25
            else: j = off[0]; nu = ev[j]
            l = VXp @ EV[:, j]
            T2 = np.abs(PX @ PY @ PX - (P + (PX - P - np.outer(l, l.conj())) / 4 + nu * np.outer(l, l.conj()))).max()
            A = (np.abs(G[np.ix_(R.I[X], R.I[Y])]) > 1e-9).astype(int)
            cov = (A @ A.T) > 0; D = ~cov; np.fill_diagonal(D, False)
            nc = comps(nX, D)
            print('%-45s X=%d (|X|=%d) Y=%d (|Y|=%d): mult(1/2)=%d nu=%.4f (T2) err %.1e; D comps %d, D edges %d, max deg X->Y %d, Y->X %d'
                  % (R.name[:45], X, nX, Y, len(R.I[Y]), mult, nu, T2, nc, int(D.sum() // 2), A.sum(1).max(), A.sum(0).max()))
print('instances:', ninst)
