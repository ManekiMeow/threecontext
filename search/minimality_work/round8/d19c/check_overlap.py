"""d19c PAIR-OVERLAP check on the rlz.py test realizations: for x != x' in X and Y another context,
  |(1/2 + D) w| <= A(u)  and  Re<g_x|Pi_Y|g_x'> >= (3/4)s s' - (1/4)(sqrt(u) A(u') + sqrt(u') A(u)),
A(u)^2 = om^2 + om*eta - eta^2 + 2 eta sqrt((3/4)om^2 + om*eta - eta^2), om^2 = (8+u)/9, eta = sqrt(u)/2;
also <w|D|w> = 2 Re<h|Dw> and |Dw|^2 = (3/4)om^2 - eta^2 + e (e = <w|E|w>)."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import rlz
def A(u):
    om = np.sqrt((8 + u)/9); eta = np.sqrt(max(u, 0))/2
    return np.sqrt(om**2 + om*eta - eta**2 + 2*eta*np.sqrt(0.75*om**2 + om*eta - eta**2))
Rs = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations()
w1 = -np.inf; w2 = -np.inf; e1 = 0; e2 = 0; n = 0
for R in Rs:
    V = R.V; psi = R.psi; d = V.shape[0]; P = np.outer(psi, psi.conj())
    Pis = [V[:, I] @ V[:, I].conj().T for I in R.I]
    E = sum(Pis) - 1.5*np.eye(d) - 1.5*P
    sv = (V.conj().T @ psi).conj().real
    for kx in range(3):
        for ky in range(3):
            if ky == kx: continue
            D = Pis[ky] - Pis[3 - kx - ky]; I = R.I[kx]
            for x in I:
                s = sv[x]
                if s**2 < 1e-12: continue
                u = 1 - 9*s**2; w = V[:, x] - s*psi; h = E @ w; e = (w.conj() @ h).real
                w1 = max(w1, np.linalg.norm(0.5*w + D @ w) - A(u))
                e1 = max(e1, abs((w.conj() @ D @ w).real - 2*(h.conj() @ D @ w).real),
                         abs(np.linalg.norm(D @ w)**2 - (0.75*(8 + u)/9 - u/4 + e)))
                for xp in I:
                    sp = sv[xp]
                    if xp == x or sp**2 < 1e-12: continue
                    up = 1 - 9*sp**2
                    ov = (V[:, x].conj() @ Pis[ky] @ V[:, xp]).real
                    w2 = max(w2, 0.75*s*sp - 0.25*(np.sqrt(max(u, 0))*A(up) + np.sqrt(max(up, 0))*A(u)) - ov); n += 1
print("|(1/2+D)w| - A(u): max %.3e (<= 0)" % w1)
print("identities <w|D|w> = 2Re<h|Dw>, |Dw|^2 = (3/4)om^2 - eta^2 + e: max err %.2e" % e1)
print("pair-overlap lower bound violation: max %.3e (<= 0) over %d ordered (pair, Y) cases" % (w2, n))
