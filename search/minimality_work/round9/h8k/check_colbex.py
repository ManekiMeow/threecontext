r"""round9/h8k: checks for COLB-EX, COLB-EX+, K2-CLOSE-EX (H8 tail algebra; no GHZ condition needed).
(A) theta_ex closed form = top generalized eigenvalue of (B, G), B = [[0, chi sqrt(nu)/2],[chi sqrt(nu)/2, chi^2]],
    G = [[1, 2 sqrt(nu) chi],[2 sqrt(nu) chi, 1]]; random complex t never exceed it, eigenvectors attain it;
    theta_min likewise; q(1/6) = (1 - chi^2 (6 + nu))/36; theta_ex < 1/6 <=> chi^2 (6 + nu) < 1;
    theta_ex <= round-8 theta* (where theta* is defined).
(B) the same on synthetic eight-plane tail models (builder of round8/h8close/check_colb.py): (nu, chi) read off the
    geometry, beta = chi Re(conj(phi) b) with phi-vector 2 P_X h = sqrt(nu) xh1 + chi xh2, plus 3.101(g).
(C) COLB-EX+ algebra: column data built as in the proof of 3.86(e) (Lambda = [[9f, 3 conj(sigma)],[3 sigma, U]],
    0 <= Lambda <= diag(9,1), 9f = n - U, first row 9 f s + 3 conj(sigma) phi = 3 s): beta := c delta + (1-U)|phi|^2
    satisfies beta >= 6 c delta/(9 - n + U) for n >= 4; degree-cost thresholds rho >= 6(n-4)/(theta(10-n)).
(D) threshold chi_* = (3 - sqrt5)/2: sup_{nu <= 1 - chi^2} theta_ex(nu, chi) - 1/6 changes sign at chi_*."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from scipy.linalg import eigh
rng = np.random.default_rng(9)
W = {}
def rec(k, v):
    v = float(v); o = W.get(k, (-np.inf, 0)); W[k] = (max(o[0], v), o[1] + 1)
def unit(v): return v / np.linalg.norm(v)
def theta_ex(nu, chi):
    a = 1 - 4 * nu * chi ** 2; b = chi ** 2 * (1 - 2 * nu)
    return (b + np.sqrt(b * b + nu * chi ** 2 * a)) / (2 * a)
def theta_min(nu, chi):
    a = 1 - 4 * nu * chi ** 2; b = chi ** 2 * (1 - 2 * nu)
    return (b - np.sqrt(b * b + nu * chi ** 2 * a)) / (2 * a)
def theta_star(nu, chi):  # round-8 COLB constant (entry 11)
    t = np.sqrt(nu)
    if chi <= .5: return chi * (t / 2 + chi) / (1 + 2 * t * chi)
    if 2 * t * chi < 1: return .25 + (chi ** 2 - .25) / (1 - 2 * t * chi)
    return np.inf
def test_pair(nu, chi, tag, ntr=400):
    g = 2 * np.sqrt(nu) * chi
    B = np.array([[0, chi * np.sqrt(nu) / 2], [chi * np.sqrt(nu) / 2, chi ** 2]]); G = np.array([[1, g], [g, 1]])
    te, tm = theta_ex(nu, chi), theta_min(nu, chi)
    w, V = eigh(B, G)
    rec(tag + " |theta_ex - top gen. eigenvalue| (rel)", abs(te - w[-1]) / max(1, abs(te)))
    rec(tag + " |theta_min - low gen. eigenvalue| (rel)", abs(tm - w[0]) / max(1, abs(tm)))
    T = rng.normal(size=(2, ntr)) + 1j * rng.normal(size=(2, ntr))
    a, b = T; ph = np.sqrt(nu) * a + chi * b
    beta = chi * (ph.conj() * b).real; u = (abs(a) ** 2 + abs(b) ** 2 + 2 * g * (a.conj() * b).real)
    nrm = abs(a) ** 2 + abs(b) ** 2
    rec(tag + " beta - t*Bt (identity)", abs(beta - np.einsum('in,ij,jn->n', T.conj(), B, T).real).max())
    rec(tag + " max (beta - theta_ex u)/|t|^2 (<= 0)", ((beta - te * u) / nrm).max())
    rec(tag + " max (theta_min u - beta)/|t|^2 (<= 0)", ((tm * u - beta) / nrm).max())
    v = V[:, -1]; ph1 = np.sqrt(nu) * v[0] + chi * v[1]
    rec(tag + " sharpness: |beta/u - theta_ex| at top eigenvector", abs(chi * (np.conj(ph1) * v[1]).real / (v @ G @ v) - te))
    q16 = (1 - 4 * nu * chi ** 2) / 36 - chi ** 2 * (1 - 2 * nu) / 6 - nu * chi ** 2 / 4
    rec(tag + " q(1/6) - (1 - chi^2(6+nu))/36", abs(q16 - (1 - chi ** 2 * (6 + nu)) / 36))
    if abs(chi ** 2 * (6 + nu) - 1) > 1e-9:
        rec(tag + " [theta_ex < 1/6] != [chi^2(6+nu) < 1] (count of mismatches)", float((te < 1 / 6) != (chi ** 2 * (6 + nu) < 1)))
    ts = theta_star(nu, chi)
    if np.isfinite(ts): rec(tag + " theta_ex - theta*_round8 (<= 0)", te - ts)
    return te
# (A) random (nu, chi) with nu + chi^2 <= 1, avoiding the singular corner nu = chi^2 = 1/2
for trial in range(4000):
    while True:
        nu = rng.uniform(0, 1); chi = rng.uniform(0, 1)
        if nu + chi ** 2 <= 1 and 1 - 4 * nu * chi ** 2 > 1e-3: break
    if trial % 10 == 0: nu = 0.0
    test_pair(nu, chi, "(A)")
# (B) synthetic tail models (as in round8/h8close/check_colb.py)
for trial in range(300):
    r = [3, 4, 5][trial % 3]; real = trial % 4 == 0
    while True:
        nuY, nuZ = rng.uniform(0.01, 0.99, 2)
        if nuY + nuZ < 0.999: break
    e = np.eye(r, dtype=complex)
    def rv(k):
        x = np.zeros(r, complex); m = r - k; x[k:] = rng.normal(size=m) + (0 if real else 1j * rng.normal(size=m)); return x
    l = e[0]
    yh1 = np.sqrt(nuY) * l + np.sqrt(1 - nuY) * e[1]
    p = -np.sqrt(nuY * nuZ / (1 - nuY)); q2 = (1 - nuY - nuZ) / (1 - nuY)
    zh1 = np.sqrt(nuZ) * l + p * e[1] + unit(rv(2)) * np.sqrt(q2)
    yh2 = unit(rv(2)); ov = np.vdot(yh2, zh1); yh2 = yh2 * (ov / abs(ov))
    t = rv(1); dz = zh1 - np.sqrt(nuZ) * l; t = t - np.vdot(dz, t) / np.vdot(dz, dz) * dz; t[0] = 0; zh2 = unit(t)
    ov = np.vdot(zh2, yh1); zh2 = zh2 * (ov / abs(ov))
    PY = np.outer(yh1, yh1.conj()) + np.outer(yh2, yh2.conj()); PZ = np.outer(zh1, zh1.conj()) + np.outer(zh2, zh2.conj())
    E = np.outer(l, l.conj()) + PY + PZ - 1.5 * np.eye(r); h = E @ l
    chis = {}
    for (X, x1, x2, PX, nu, nup, xp1) in (("Y", yh1, yh2, PY, nuY, nuZ, zh1), ("Z", zh1, zh2, PZ, nuZ, nuY, yh1)):
        chi = 2 * np.sqrt(nup) * np.vdot(x2, xp1).real; chis[X] = chi
        if 1 - 4 * nu * chi ** 2 < 1e-3: continue
        Gm = 4 * np.array([[np.vdot(E @ a_, E @ b_) for b_ in (x1, x2)] for a_ in (x1, x2)])
        rec("(B) 4<E xh_i|E xh_j> - G_X", abs(Gm - np.array([[1, 2 * np.sqrt(nu) * chi], [2 * np.sqrt(nu) * chi, 1]])).max())
        rec("(B) 2 P_X h - (sqrt(nu) xh1 + chi xh2)", abs(2 * PX @ h - (np.sqrt(nu) * x1 + chi * x2)).max())
        # event tails: random g in the span of x1, x2, coordinates t = (a, b); u = 4|P_E-part|^2 = t*Gt, phi = <2P_X h|g>
        T = rng.normal(size=(2, 50)) + 1j * rng.normal(size=(2, 50))
        gs = np.outer(x1, T[0]) + np.outer(x2, T[1])
        u = 4 * np.linalg.norm(E @ gs, axis=0) ** 2; ph = (2 * PX @ h).conj() @ gs; bb = T[1]
        beta = chi * (ph.conj() * bb).real
        te = theta_ex(nu, chi)
        rec("(B) u - t*Gt", abs(u - (abs(T[0]) ** 2 + abs(T[1]) ** 2 + 4 * np.sqrt(nu) * chi * (T[0].conj() * T[1]).real)).max())
        rec("(B) max (beta - theta_ex u)/|t|^2 (<= 0)", ((beta - te * u) / (abs(T[0]) ** 2 + abs(T[1]) ** 2)).max())
        rec("(B) omega - 1 (<= 0)", nu + chi ** 2 - 1)
        rec("(B) 3.101(g): chi_X^2 - 4 nu'(1-nuY-nuZ)/(1-nu_X) (<= 0)", chi ** 2 - 4 * nup * (1 - nuY - nuZ) / (1 - nu))
# (C) COLB-EX+ algebra on synthetic column data
for trial in range(200000):
    n = int(rng.integers(4, 10)); U = rng.uniform(0, 1); f = (n - U) / 9
    if f > 1: continue
    smax = np.sqrt(max(0, min(f * U, (1 - f) * (1 - U))))
    sig = smax * np.sqrt(rng.uniform()) * np.exp(2j * np.pi * rng.uniform())
    if abs(sig) < 1e-9: continue
    Lam = np.array([[9 * f, 3 * np.conj(sig)], [3 * sig, U]])
    rec("(C) min eig Lambda, min eig diag(9,1) - Lambda (>= 0, printed negated)", -min(np.linalg.eigvalsh(Lam).min(), np.linalg.eigvalsh(np.diag([9, 1]) - Lam).min()))
    c = rng.uniform(1e-4, 1 / 9); s = np.sqrt(c)
    phi = s * (1 - 3 * f) / np.conj(sig)   # first row: 9 f s + 3 conj(sig) phi = 3 s
    delta = n - 3 - U
    rec("(C) first row residual", abs(9 * f * s + 3 * np.conj(sig) * phi - 3 * s))
    rec("(C) 3.86(e) second bound: c delta^2 - (9-n+U)(1-U)|phi|^2 (<= 0)", c * delta ** 2 - (9 - n + U) * (1 - U) * abs(phi) ** 2)
    beta = c * delta + (1 - U) * abs(phi) ** 2
    rec("(C) COLB-EX+: 6 c delta/(9-n+U) - beta (<= 0, relative)", (6 * c * delta / (9 - n + U) - beta) / beta)
    rec("(C) degree cost: 6(n-4)/(10-n) - beta/c (<= 0)", 6 * (n - 4) / (10 - n) - beta / c)
# (D) threshold chi_* = (3 - sqrt5)/2
chs = (3 - np.sqrt(5)) / 2
rec("(D) chi_*^2 - (7 - 3 sqrt5)/2", abs(chs ** 2 - (7 - 3 * np.sqrt(5)) / 2))
for dch, sgn in ((-1e-7, -1), (1e-7, 1)):
    ch = chs + dch; nus = np.linspace(0, 1 - ch ** 2, 20001)
    m = max(theta_ex(nus, ch)) - 1 / 6
    rec("(D) sign check sup_nu theta_ex - 1/6 at chi_* %+.0e (should be %s): violation" % (dch, '<0' if sgn < 0 else '>0'), float(np.sign(m) != sgn))
for k, v in W.items(): print("  %-86s max %.2e (%d)" % (k, v[0], v[1]))
