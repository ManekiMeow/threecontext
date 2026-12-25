"""Referee: independent float test of the STATEMENT certified by ref_bb_iv mode 3 (r,r): for all principal angles with
D_AB >= tau and all reflections W_A (t, phi), W_B (t'), g := min_{mu>=0} [tr(W_A + W_B - mu Lam)_+ - mu/4] <= target.
(g equals max{tr((W_A+W_B)Q) : 0 <= Q <= 1, tr(Lam Q) <= -1/4} by SDP duality.) Maximise g by random search + Nelder-Mead."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from scipy.optimize import minimize_scalar, minimize
tau = float(sys.argv[1]); target = float(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3])); nst = int(sys.argv[4])
def setup(p):
    t8, t9, t, ph, tb = p
    c8, s8, c9, s9 = np.cos(t8), np.sin(t8), np.cos(t9), np.sin(t9)
    u8 = np.array([c8, s8, 0, 0], complex); u9 = np.array([0, 0, c9, s9], complex)
    v8 = np.array([c8, -s8, 0, 0], complex); v9 = np.array([0, 0, c9, -s9], complex)
    f = np.exp(1j * ph)
    top = np.cos(t / 2) * u9 + np.sin(t / 2) * f * u8; bot = np.cos(t / 2) * f * u8 - np.sin(t / 2) * u9
    WA = np.outer(top, top.conj()) - np.outer(bot, bot.conj())
    topb = np.cos(tb / 2) * v9 + np.sin(tb / 2) * v8; botb = np.cos(tb / 2) * v8 - np.sin(tb / 2) * v9
    WB = np.outer(topb, topb.conj()) - np.outer(botb, botb.conj())
    k8, k9 = np.cos(2 * t8), np.cos(2 * t9)
    Lam = np.diag([k8 * (1 + k8), -k8 * (1 - k8), k9 * (1 + k9), -k9 * (1 - k9)])
    DAB = abs(k8 ** 2 - .25) + abs(k9 ** 2 - .25); q = k8 * (1 - k8) + k9 * (1 - k9)
    return WA + WB, Lam, DAB, q
def g(p):
    M, Lam, DAB, q = setup(p)
    if DAB < tau or q < 0.25: return -10 + min(0, DAB - tau) + min(0, q - .25)
    h = lambda mu: np.clip(np.linalg.eigvalsh(M - mu * Lam), 0, None).sum() - mu / 4
    r = minimize_scalar(h, bounds=(0, 50), method="bounded", options={"xatol": 1e-10})
    return min(r.fun, h(0), h(50))
best = -9; bp = None
for s in range(nst):
    p0 = np.array([rng.uniform(0, np.pi / 4), rng.uniform(0, np.pi / 4), rng.uniform(0, np.pi), rng.uniform(0, np.pi), rng.uniform(0, np.pi)])
    if g(p0) < -5: continue
    r = minimize(lambda p: -g(p), p0, method="Nelder-Mead", options={"xatol": 1e-9, "fatol": 1e-12, "maxiter": 3000})
    if -r.fun > best: best = -r.fun; bp = r.x
M, Lam, DAB, q = setup(bp)
print("tau %.4f target %.4f: max over %d starts of min_mu dual = %.6f (D_AB = %.5f, k = %.4f %.4f, params %s)" % (tau, target, nst, best, DAB, np.cos(2 * bp[0]), np.cos(2 * bp[1]), np.round(bp, 4)))
