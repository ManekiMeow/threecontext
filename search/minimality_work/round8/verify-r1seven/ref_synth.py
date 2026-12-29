"""Referee's own checks on seven-plane subspace models (round5/seven/synth_bc.py generator, plus a modified generator
in which P_C1 l_perp has components outside c1 for x = 11, 12).  Checks: Delta_AB = ||2 Pi_B Pi_C l||^2, Delta_AC =
||2 Pi_C Pi_B l||^2 (Delta_XY from the trace formula of 3.91(c)); theta_AX from the actual principal cosines of
(A', X') vs sqrt((nu_X - 1/4)^2 + 3a/4); theta_BC vs |nu_BC - 1/4|; constraints (i), (ii); mu = <l|h> = nu_B + nu_C - 1/2;
R1-AROW per-vector identity Delta_Y(g) = +-(sqrt3/2) alpha lambda conj(mu) - Delta_AY |lambda|^2 for random g in S_A;
||h|| = 1/2 and nu_B <= beta."""
import sys
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round5/seven')
import numpy as np
from synth_bc import build, rand_in, unit, proj
rng = np.random.default_rng(2026)
def cosines(S1, S2, psi):
    P1 = proj(S1) - np.outer(psi, psi.conj()); P2 = proj(S2) - np.outer(psi, psi.conj())
    V1 = np.linalg.svd(P1)[0][:, :len(S1) - 1]; V2 = np.linalg.svd(P2)[0][:, :len(S2) - 1]
    return np.linalg.svd(V1.conj().T @ V2, compute_uv=False)
err = {}
def upd(k, v): err[k] = max(err.get(k, 0), abs(v))
viol = 0; nm = 0
for x in (10, 11, 12):
    for wide in (False, True):
        for _ in range(10):
            M = build(x, rng, wide=wide); nm += 1
            d = M['d']; I = np.eye(d); PA, PB, PC, P, psi = M['PA'], M['PB'], M['PC'], M['P'], M['psi']
            E = PA + PB + PC - 1.5 * I - 1.5 * P
            l, m, al = M['l'], M['m'], M['alpha']; a = al ** 2; h = E @ l
            bp, lp = M['bp'], M['lperp']; beta = np.vdot(bp, lp)
            bp = bp * beta / abs(beta); beta = np.vdot(bp, lp)          # rephase b' so that beta = <b'|l_perp> > 0
            upd('beta_real', beta.imag); beta = beta.real; tau = 3 * a / (8 * beta)
            PC1 = proj(M['Cp']); w = PC1 @ bp; q = PC1 @ lp
            nu = np.linalg.norm(w) ** 2; nB = np.linalg.norm(PB @ l) ** 2; nC = np.linalg.norm(PC @ l) ** 2
            D = lambda PX, PY: (4 * np.trace(PX @ E @ PY @ E) - 2 * np.trace(PX @ PY @ E)).real
            DAB, DAC = D(PA, PB), D(PA, PC)
            upd('DAB=|2PbPcl|^2', DAB - 4 * np.linalg.norm(PB @ PC @ l) ** 2)
            upd('DAC=|2PcPbl|^2', DAC - 4 * np.linalg.norm(PC @ PB @ l) ** 2)
            upd('DAB formula', DAB - (0.75 * a + 4 * tau ** 2)); upd('DAC formula', DAC - (0.75 * a + 4 * beta ** 2 * nu))
            upd('<w|q>=-tau', np.vdot(w, q) + tau)
            for (S2, nX, key) in ((M['SB'], nB, 'thAB'), (M['SC'], nC, 'thAC')):
                k = cosines(M['SA'], S2, psi); th = np.sum(np.abs(k ** 2 - 0.25))
                upd(key, th - np.sqrt((nX - 0.25) ** 2 + 0.75 * a))
            k = cosines(M['SB'], M['SC'], psi); upd('thBC', np.sum(np.abs(k ** 2 - 0.25)) - abs(nu - 0.25))
            # constraints
            if tau ** 2 > nu * (nC - 0.75 * a) + 1e-12: viol += 1
            if (beta + tau) ** 2 > (1 - nu) * (1 - nC - a / 4) + 1e-12: viol += 1
            if nB + nC > 1 + 1e-12 or a > 1 / 3 + 1e-12 or nB > beta + 1e-12: viol += 1
            if x == 10: upd('(i) equality x=10', tau ** 2 - nu * (nC - 0.75 * a))
            upd('|h|=1/2', np.linalg.norm(h) - 0.5); upd('mu', np.vdot(l, h) - (nB + nC - 0.5))
            for _ in range(5):
                g = rand_in(M['SA'], rng); lam = np.vdot(l, g); mu_ = np.vdot(m, g)
                for (PY, sg, DY) in ((PB, 1, DAB), (PC, -1, DAC)):
                    lhs = 2 * np.vdot(g, PY @ E @ g) - 4 * np.linalg.norm(PY @ E @ g) ** 2
                    upd('AROW', lhs - (sg * np.sqrt(3) / 2 * al * lam * np.conj(mu_) - DY * abs(lam) ** 2))
print("models", nm, "constraint violations", viol)
for k, v in err.items(): print("  %-22s %.2e" % (k, v))
