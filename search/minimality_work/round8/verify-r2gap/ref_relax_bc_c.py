"""Referee: COMPLEX version of the attack's opt_relax_bc.py (RG-RELAX with free tilt, D_BC >= 7/12 imposed, maximise
min(D_AB, D_AC)); the attack's script uses real L, B1, C1 only. usage: m n1 k seed reps [eps_min]"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from scipy.optimize import minimize
m, n1, k = [int(v) for v in sys.argv[1:4]]; seed, reps = int(sys.argv[4]), int(sys.argv[5]); emin = float(sys.argv[6]) if len(sys.argv) > 6 else 0.
rng = np.random.default_rng(seed); n = m + n1; I = np.eye(n); ph = I[:, :m]; R1 = I[:, m:]; r3 = np.sqrt(3) / 2
H = lambda M: M.conj().T
def unp(v):
    i = 0; out = []
    for rows, cols in ((n, 2), (n1, 2), (n1, k)):
        sz = rows * cols; M = v[i:i + sz].reshape(rows, cols) + 1j * v[i + sz:i + 2 * sz].reshape(rows, cols); i += 2 * sz
        out.append(np.linalg.qr(M)[0])
    return out[0], R1 @ out[1], R1 @ out[2]
tn = lambda M: np.abs(np.linalg.eigvalsh((M + H(M)) / 2)).sum()
def Ds(v):
    L, B1, C1 = unp(v); PL = L @ H(L)
    FB = np.hstack([r3 * ph, B1]); FC = np.hstack([-r3 * ph, C1])
    pB = np.diag(np.r_[np.zeros(m), np.ones(2)]) / 4; pC = np.diag(np.r_[np.zeros(m), np.ones(k)]) / 4
    return np.array([tn(H(FB) @ PL @ FB - pB), tn(H(FC) @ PL @ FC - pC) - (k - 2) / 4, tn(H(B1) @ C1 @ H(C1) @ B1 - np.eye(2) / 4)])
def con(v): L, B1, C1 = unp(v); PL = L @ H(L); return np.trace(PL @ B1 @ H(B1) @ C1 @ H(C1)).real + .375 * np.trace(H(ph) @ PL @ ph).real + 1 / 8
def eps(v): L = unp(v)[0]; return (np.abs(L[:m]) ** 2).sum()
nv = 2 * (n * 2 + n1 * 2 + n1 * k); best = None
for _ in range(reps):
    x0 = np.concatenate([rng.normal(size=nv), [.3]])
    cons = [{'type': 'eq', 'fun': lambda x: con(x[:-1])}, {'type': 'ineq', 'fun': lambda x: eps(x[:-1]) - emin}] + \
           [{'type': 'ineq', 'fun': (lambda x, w=w: Ds(x[:-1])[w] - x[-1])} for w in range(2)] + [{"type": "ineq", "fun": lambda x: Ds(x[:-1])[2] - 7 / 12}]
    r = minimize(lambda x: -x[-1], x0, constraints=cons, method='SLSQP', options={'maxiter': 400, 'ftol': 1e-11})
    if abs(con(r.x[:-1])) < 1e-8 and eps(r.x[:-1]) > emin - 1e-8 and Ds(r.x[:-1])[2] >= 7 / 12 - 1e-8:
        d = Ds(r.x[:-1]); val = d[:2].min()
        if best is None or val > best[0]: best = (val, np.round(d, 4), round(eps(r.x[:-1]), 5))
print("COMPLEX RELAX-BC m=%d n1=%d k=%d eps>=%.3f seed %d reps %d: max-min=%s" % (m, n1, k, emin, seed, reps, best), flush=True)
