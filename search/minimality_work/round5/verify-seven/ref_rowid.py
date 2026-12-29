"""Referee check of SEV-GD in the exact stated form on the 21 test realizations of round3/verify-d20/rlz.py:
3 c_x (1 - 3 f_Z(x)) = Delta_GD(g_x) + 4 sum_{z not in N_Z(x)} |<g_z|E g_x>|^2,
Delta_GD(g) = ||Eg||^2 + ||Pi_Z g||^2 - 1/4 - (3/4)|<psi|g>|^2 - 4||Pi_Z E g||^2, and Delta_GD = 2<g|Pi_Z E|g> - 4||Pi_Z E g||^2
(imaginary part 0 at events).  Also the operator identity for all ordered pairs, and on random subspace triples."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import warnings; warnings.filterwarnings("ignore")
import numpy as np
import rlz
Rs = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations()
w = dict(row=0.0, im=0.0, op=0.0, deltaeq=0.0); cnt = 0; names = []
for R in Rs:
    names.append(R.name)
    G = R.V.conj().T @ R.V; E = R.E; psi = R.psi
    for X in range(3):
        for Z in range(3):
            if Z == X: continue
            PX, PZ = R.Pi[X], R.Pi[Z]
            w['op'] = max(w['op'], np.abs(PX @ (PZ @ E + E @ PZ) @ PX - (PX @ E @ E @ PX + PX @ PZ @ PX - PX / 4 - 0.75 * R.P)).max())
            for x in R.I[X]:
                if R.c[x] < 1e-12: continue
                g = R.V[:, x]
                N = [z for z in R.I[Z] if abs(G[x, z]) > 1e-9]; notN = [z for z in R.I[Z] if z not in N]
                f = R.c[N].sum()
                Eg = E @ g
                dgd = np.linalg.norm(Eg)**2 + np.linalg.norm(PZ @ g)**2 - .25 - .75 * abs(np.vdot(psi, g))**2 - 4 * np.linalg.norm(PZ @ Eg)**2
                dc = 2 * np.vdot(g, PZ @ Eg) - 4 * np.linalg.norm(PZ @ Eg)**2
                tail = 4 * sum(abs(np.vdot(R.V[:, z], Eg))**2 for z in notN)
                w['row'] = max(w['row'], abs(3 * R.c[x] * (1 - 3 * f) - dgd - tail))
                w['im'] = max(w['im'], abs(dc.imag)); w['deltaeq'] = max(w['deltaeq'], abs(dc - dgd)); cnt += 1
# random subspace triples with common psi (no realization)
rng = np.random.default_rng(5); wr = 0.0
for _ in range(30):
    d = int(rng.integers(6, 14)); psi = np.zeros(d, complex); psi[0] = 1
    Ps = []
    for _k in range(3):
        r = int(rng.integers(2, d - 1))
        M = np.column_stack([psi] + [rng.normal(size=d) + 1j * rng.normal(size=d) for _ in range(r - 1)])
        Q = np.linalg.qr(M)[0]; Ps.append(Q @ Q.conj().T)
    P = np.outer(psi, psi.conj()); E = sum(Ps) - 1.5 * np.eye(d) - 1.5 * P
    for X in range(3):
        for Z in range(3):
            if X == Z: continue
            PX, PZ = Ps[X], Ps[Z]
            wr = max(wr, np.abs(PX @ (PZ @ E + E @ PZ) @ PX - (PX @ E @ E @ PX + PX @ PZ @ PX - PX / 4 - 0.75 * P)).max())
print('realizations:', len(Rs), ' event-context pairs:', cnt)
for k, v in w.items(): print('%-10s %.3e' % (k, v))
print('operator identity on 30 random subspace triples with common psi: %.3e' % wr)
