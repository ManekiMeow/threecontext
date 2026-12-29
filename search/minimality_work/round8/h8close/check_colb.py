r"""round8/h8close: synthetic check of the H8 tail algebra behind COLB / K2-SUB (no GHZ condition needed).
Tail space R = C^r (r = 3,4,5) with l, yh1, yh2, zh1, zh2 as in Theorem 3.76(b)(3) (built as in round7/verify-eight3/
ref_synth8.py). E_R = ll^* + P_{Y_R} + P_{Z_R} - 3/2.  Tests, for X in {Y, Z}:
 (G)    4 <E xh_i|E xh_j> = G_X = [[1, 2 sqrt(nu) chi],[2 sqrt(nu) chi, 1]],  chi = 2 sqrt(nu') tau_X
 (W)    2 P_{X_R} P_{X'_R} l = chi xh_2 ;  2 P_{X_R} E l = sqrt(nu) <.|..> : phi-vector 2P_X h = sqrt(nu) xh_1 + chi xh_2
 (THETA) for random t in C^2 (and near-extremal t): if chi <= 1/2 then chi Re(conj(phi) b) <= theta t^*G t,
        theta = chi(sqrt(nu)/2 + chi)/(1 + 2 sqrt(nu) chi), phi = sqrt(nu) a + chi b  (and theta <= 1/4)."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
rng = np.random.default_rng(8)
W = {}
def rec(k, v):
    v = float(v); o = W.get(k, (-np.inf, 0)); W[k] = (max(o[0], v), o[1] + 1)
def unit(v): return v / np.linalg.norm(v)
for trial in range(400):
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
    for (x1, x2, PX, PXp, nu, nup, xp1) in ((yh1, yh2, PY, PZ, nuY, nuZ, zh1), (zh1, zh2, PZ, PY, nuZ, nuY, yh1)):
        tau = np.vdot(x2, xp1).real; chi = 2 * np.sqrt(nup) * tau
        Gm = 4 * np.array([[np.vdot(E @ a, E @ b) for b in (x1, x2)] for a in (x1, x2)])
        g = 2 * np.sqrt(nu) * chi
        rec("(G) 4<E xh_i|E xh_j> = [[1, 2 sqrt(nu)chi],[.., 1]]", abs(Gm - np.array([[1, g], [g, 1]])).max())
        rec("(W) 2 P_X P_X' l = chi xh_2", abs(2 * PX @ PXp @ l - chi * x2).max())
        rec("(W) 2 P_X h = sqrt(nu) xh_1 + chi xh_2", abs(2 * PX @ h - (np.sqrt(nu) * x1 + chi * x2)).max())
        rec("omega = nu + chi^2 <= 1: excess", nu + chi ** 2 - 1)
        th = chi * (np.sqrt(nu) / 2 + chi) / (1 + g)
        if chi <= .5:
            rec("(THETA) theta - 1/4 (<= 0)", th - .25)
            T = rng.normal(size=(2, 2000)) + 1j * rng.normal(size=(2, 2000))
            # near-extremal direction: top eigenvector of chi*Re-form minus theta*G
            Mq = np.array([[0, chi * np.sqrt(nu) / 2], [chi * np.sqrt(nu) / 2, chi ** 2]]) - th * np.array([[1, g], [g, 1]])
            w, Vv = np.linalg.eigh(Mq); T = np.column_stack([T, Vv[:, -1]])
            a, b = T; ph = np.sqrt(nu) * a + chi * b; u = abs(a) ** 2 + abs(b) ** 2 + g * 2 * (a.conj() * b).real
            rec("(THETA) max chi Re(conj(phi) b) - theta u over t (<= 0), normalised by |t|^2", ((chi * (ph.conj() * b).real - th * u) / (abs(a) ** 2 + abs(b) ** 2)).max())
            rec("(THETA) top eigenvalue of [chi Re form - theta G] (<= 0)", w[-1])
for k, v in W.items(): print("  %-72s max %.2e (%d)" % (k, v[0], v[1]))
