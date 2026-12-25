"""Synthetic check (synth_bc.py models, x = 10, 11, 12, complex tails) of the per-vector identities used in R1-AROW:
 for g in S_A, lambda = <l|g>, mu = <m|g>, h = El:
  (1) 2<Pi_B h|g> = (sqrt3/2) alpha mu + nu_B lambda;   (2) 2<g|Pi_B E|g> - 4||Pi_B E g||^2 = (sqrt3/2) alpha lambda conj(mu) - Delta_AB |lambda|^2;
  (3) same for C with alpha -> -alpha, nu_B -> nu_C, Delta_AB -> Delta_AC;  (4) ||h|| = 1/2, <l|h> = nu_B + nu_C - 1/2;
  (5) 4||Pi_B h||^2 = gamma^2 = (beta + 2 tau)^2, Delta_AB = gamma^2 - nu_B = 3a/4 + 4 tau^2."""
import sys
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round5/seven')
import numpy as np
from synth_bc import build, rand_in
rng = np.random.default_rng(11); err = 0; nmod = 0
for x in (10, 11, 12):
    for wide in (False, True):
        for _ in range(8):
            M = build(x, rng, wide=wide); nmod += 1
            d = M['d']; I = np.eye(d)
            PA, PB, PC, P = M['PA'], M['PB'], M['PC'], M['P']
            E = PA + PB + PC - 1.5 * I - 1.5 * P
            l, m, al = M['l'], M['m'], M['alpha']; h = E @ l
            nB = np.linalg.norm(PB @ l) ** 2; nC = np.linalg.norm(PC @ l) ** 2
            DAB = 4 * np.trace(PA @ E @ PB @ E).real - 2 * np.trace(PA @ PB @ E).real
            DAC = 4 * np.trace(PA @ E @ PC @ E).real - 2 * np.trace(PA @ PC @ E).real
            a = al ** 2; beta = abs(np.vdot(M['bp'], M['lperp'])); tau = 3 * a / (8 * beta)
            err = max(err, abs(np.linalg.norm(h) - 0.5), abs(np.vdot(l, h) - (nB + nC - 0.5)),
                      abs(4 * np.linalg.norm(PB @ h) ** 2 - (beta + 2 * tau) ** 2), abs(DAB - (0.75 * a + 4 * tau ** 2)))
            for _ in range(5):
                g = rand_in(M['SA'], rng); lam = np.vdot(l, g); mu = np.vdot(m, g)
                err = max(err, abs(2 * np.vdot(PB @ h, g) - (np.sqrt(3) / 2 * al * mu + nB * lam)),
                          abs(2 * np.vdot(PC @ h, g) - (-np.sqrt(3) / 2 * al * mu + nC * lam)))
                for (PY, sg, D) in ((PB, 1, DAB), (PC, -1, DAC)):
                    lhs = 2 * np.vdot(g, PY @ E @ g) - 4 * np.linalg.norm(PY @ E @ g) ** 2
                    err = max(err, abs(lhs - (sg * np.sqrt(3) / 2 * al * lam * np.conj(mu) - D * abs(lam) ** 2)))
print("models:", nmod, " max error %.1e" % err)
