# entry 7/8 checks: (1) generic edge inequality |<g_x|g_y> - 3 s_x s_y| <= sqrt(1-c_x) sqrt(1-9c_y) on every edge
# (both orientations) of every test realization (base, extra = blow-ups/degenerate, splits);
# (2) edge formula <g_x|E|g_y> = <g_x|g_y>/2 - (3/2) s_x s_y on every edge; (3) min cross degree.
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases

def run(R):
    R = fix_phases(R)
    G = R.V.conj().T @ R.V
    s = (R.V.conj().T @ R.psi)            # <g_x|psi>, real >= 0 after fix_phases
    assert np.abs(s.imag).max() < 1e-10
    s = s.real; c = s ** 2
    E = R.E
    adj = np.abs(G) > 1e-9; np.fill_diagonal(adj, False)
    worst_ineq, worst_edge, mindeg = -1e9, 0.0, 99
    for k in range(3):
        for l in range(3):
            if k == l: continue
            for x in R.I[k]:
                Ny = [y for y in R.I[l] if adj[x, y]]
                mindeg = min(mindeg, len(Ny))
                for y in Ny:
                    if c[x] < 1e-12 or c[y] < 1e-12: continue
                    lhs = abs(G[x, y] - 3 * s[x] * s[y]); rhs = np.sqrt(max(0, 1 - c[x])) * np.sqrt(max(0, 1 - 9 * c[y]))
                    worst_ineq = max(worst_ineq, lhs - rhs)
                    ef = R.V[:, x].conj() @ E @ R.V[:, y] - (G[x, y] / 2 - 1.5 * s[x] * s[y])
                    worst_edge = max(worst_edge, abs(ef))
    return worst_ineq, worst_edge, mindeg

for R in base_realizations() + extra_realizations() + split_realizations():
    wi, we, md = run(R)
    print("%-48s max(lhs-rhs) %+.3e  edge-formula err %.1e  min cross degree %d" % (R.name[:48], wi, we, md))
