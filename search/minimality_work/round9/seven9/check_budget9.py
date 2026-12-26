"""seven9: subspace-level inputs of the budget eps_tot <= 1/4 + Delta_BC on exact-trine models (d = 19, 20):
tr(Pi_A Pi_B Pi_C) = 0 (triple constraint; = 0 for events by triangle-freeness), 2 Re tr(Pi_B Pi_C E) = 1/4,
4 tr(Pi_B E Pi_C E) = 1/4 + Delta_BC, Delta_BC <= 3/16, a <= 1/4."""
import numpy as np
src = open('/home/user/threecontext/search/minimality_work/round9/seven9/check_trine9.py').read().split('nm = 0')[0]
ns = {}; exec(src, ns)
err = {}
def upd(k, v): err[k] = max(err.get(k, 0.0), abs(v))
mx = -1
for d19 in (True, False):
    for _ in range(300):
        M = ns['model'](d19); d = M['d']; I = np.eye(d); psi = M['psi']; P = np.outer(psi, psi)
        PA, PB, PC = ns['proj'](M['SA']), ns['proj'](M['SB']), ns['proj'](M['SC'])
        E = PA + PB + PC - 1.5 * I - 1.5 * P
        upd('tr(PaPbPc)', np.trace(PA @ PB @ PC)); upd('2tr(PbPcE)-1/4', 2 * np.trace(PB @ PC @ E) - 0.25)
        DBC = 4 * np.trace(PB @ E @ PC @ E) - 2 * np.trace(PB @ PC @ E)
        upd('4tr(PbEPcE)-1/4-DBC', 4 * np.trace(PB @ E @ PC @ E) - 0.25 - DBC)
        mx = max(mx, DBC - 3 / 16, M['a'] - 0.25)
print({k: '%.1e' % v for k, v in err.items()}, " max(Delta_BC - 3/16, a - 1/4) =", mx)
