"""Check of ORD on all test realizations: for x != x' in X and both orders (Y,Z):
  slack = 8/45 + 6 s s' Re<g_x|Pi_Y Pi_Z|g_x'> - c - c' >= 0, and slack = <S, G> for the certificate S (identity).
Also the closed formula X_xx' = (9/8)ss' + <h|h'>/2 - (<h|v'> - <v|h'>)/4 with h = Eg, v = D w, D = Pi_Y - Pi_Z, w = g - s psi;
and the set of ordered pairs without a path (combinatorially) versus u + u' >= 2/5."""
import os, sys, json
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from fractions import Fraction as Fr
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
from cert_path import build, MU
lam = [Fr(s) for s in json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "cert_path.json")))]
S = np.array([[float(v) for v in r] for r in build(lam, MU, Fr(0))])
tot = 0; worst_id = 0; worst_form = 0; minslack = 9; npath = 0; worst_miss = 9; viol = 0
for R in base_realizations() + extra_realizations() + split_realizations():
    fix_phases(R); V = R.V; psi = R.psi; ov = (V.conj().T @ psi).real; c = ov**2
    adj = np.abs(V.conj().T @ V) > 1e-9
    ms = 9; miss = 0; mm = 9
    for X in range(3):
        for (Y, Z) in (((X+1) % 3, (X+2) % 3), ((X+2) % 3, (X+1) % 3)):
            PY, PZ = R.Pi[Y], R.Pi[Z]; D = PY - PZ
            Aby = adj[np.ix_(R.I[X], R.I[Y])].astype(int); Byz = adj[np.ix_(R.I[Y], R.I[Z])].astype(int); Czx = adj[np.ix_(R.I[Z], R.I[X])].astype(int)
            paths = Aby @ Byz @ Czx
            for i, x in enumerate(R.I[X]):
                for j, xp in enumerate(R.I[X]):
                    if i == j or c[x] < 1e-12 or c[xp] < 1e-12: continue
                    gx, gp = V[:, x], V[:, xp]; s, sp = ov[x], ov[xp]
                    vec = np.column_stack([psi, s*gx, sp*gp, s*PY@gx, s*PZ@gx, sp*PY@gp, sp*PZ@gp])
                    G = (vec.conj().T @ vec).real
                    Xv = np.vdot(PY@gx, PZ@gp)
                    slack = 8/45 + 6*s*sp*Xv.real - c[x] - c[xp]
                    worst_id = max(worst_id, abs(np.sum(S*G) - slack))
                    h, hp = R.E@gx, R.E@gp; w, wp = gx - s*psi, gp - sp*psi; v, vp = D@w, D@wp
                    form = 9/8*s*sp + np.vdot(h, hp)/2 - (np.vdot(h, vp) - np.vdot(v, hp))/4
                    worst_form = max(worst_form, abs(form - Xv))
                    ms = min(ms, slack); tot += 1
                    if paths[i, j] == 0:
                        miss += 1; uu = 2 - 9*(c[x] + c[xp]); mm = min(mm, uu)
                        if uu < 0.4: viol += 1
    print("%-50s min slack %.5f  ordered pairs without path %3d  min u+u' there %s" % (R.name[:50], ms, miss, "%.4f" % mm if miss else "-"))
    minslack = min(minslack, ms); npath += miss
print("pairs tested", tot, " identity err %.1e  closed-formula err %.1e  min slack %.5f  missing %d  violations %d" % (worst_id, worst_form, minslack, npath, viol))
