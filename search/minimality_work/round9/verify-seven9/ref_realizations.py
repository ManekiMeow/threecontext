"""Referee check for seven9: the general-realization ingredients of S9-ROW / S9-SCORE on the 21 test realizations of
round3/verify-d20/rlz.py (base, extra = blow-ups/complex/degenerate, splits). No test realization has an exact-trine
pair, so the exact-trine specialisations are tested on subspace models (ref_models.py); here we test the general forms:
 (G1) for every ordered pair (Y, X) and every y in Y:  p_y(n_y - 3 - U_y) = 9 eps_y - 9u_y/4 - 9 theta_y,
      n_y = |N_X(y)|, U_y = sum_{x in N_X(y)} u_x, eps_y = 4 sum_{x in N_X(y)} |<g_x|E g_y>|^2,
      theta_y = <g_y|Theta_YX|g_y> = ||Pi_X g_y||^2 - 1/4 - 3c_y/4   (S9-ROW is the case Theta_YX = 0);
 (G2) 2 Re tr(Pi_X Pi_Y E) = tr(Pi_X Pi_Y) - 3 (= 1/4 when Theta = 0 and |X| = 10); (G3) tr(Pi_A Pi_B Pi_C) = 0;
 (G4) counting identity of S9-SCORE(a) in general form:
      sum_y t_y = 9 - 4(|X| - 9) + sum_y p_y e_y - sum_x u_x e_x + W,  e = n - 4, W = sum_{x~y} u_x u_y;
 (G5) sum_{y} eps_y = sum_{x} eps_x;
 (info) how often the exact-trine bound 4|<g_x|E g_y>|^2 <= u_x u_y fails in general realizations."""
import sys, numpy as np
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import rlz
Rs = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations()
err = {}
def upd(k, v): err[k] = max(err.get(k, 0.0), abs(float(v)))
nev = 0; viol_info = 0; pairs_info = 0
for R in Rs:
    G = R.V.conj().T @ R.V; E = R.E; c = R.c; u = 1 - 9 * c; p = 9 * c
    adj = np.abs(G) > 1e-9; np.fill_diagonal(adj, False)
    upd('Lemma 1.1: u = 4|Eg|^2', np.max(np.abs(u - 4 * np.linalg.norm(E @ R.V, axis=0) ** 2)))
    upd('G3 tr(PaPbPc)', abs(np.trace(R.Pi[0] @ R.Pi[1] @ R.Pi[2])))
    EG = R.V.conj().T @ E @ R.V          # <g_x|E g_y>
    for Yk in range(3):
        for Xk in range(3):
            if Xk == Yk: continue
            IY, IX = R.I[Yk], R.I[Xk]
            PX, PY = R.Pi[Xk], R.Pi[Yk]
            upd('G2 2Re tr(PxPyE) = tr(PxPy) - 3', 2 * np.trace(PX @ PY @ E).real - (np.trace(PX @ PY).real - 3))
            ts = 0; epsY = 0
            for y in IY:
                N = [x for x in IX if adj[x, y]]
                n = len(N); U = u[N].sum()
                eps = 4 * np.sum(np.abs(EG[N, y]) ** 2)
                th = np.linalg.norm(PX @ R.V[:, y]) ** 2 - 0.25 - 0.75 * c[y]
                upd('G1 row identity (general, with theta)', p[y] * (n - 3 - U) - (9 * eps - 9 * u[y] / 4 - 9 * th))
                ts += p[y] * (n - 3 - U); epsY += eps; nev += 1
                for x in N:
                    pairs_info += 1
                    if 4 * abs(EG[x, y]) ** 2 > u[x] * u[y] + 1e-12: viol_info += 1
            nX = {x: sum(1 for y in IY if adj[x, y]) for x in IX}
            nY = {y: sum(1 for x in IX if adj[x, y]) for y in IY}
            W = sum(u[x] * u[y] for x in IX for y in IY if adj[x, y])
            rhs = 9 - 4 * (len(IX) - 9) + sum(p[y] * (nY[y] - 4) for y in IY) - sum(u[x] * (nX[x] - 4) for x in IX) + W
            upd('G4 counting identity (general SCORE(a))', ts - rhs)
            epsX = sum(4 * np.sum(np.abs(EG[[y for y in IY if adj[x, y]], x]) ** 2) for x in IX)
            upd('G5 sum eps_Y = sum eps_X', epsY - epsX)
print('realizations:', len(Rs), ' (event, ordered pair) instances:', nev)
for k, v in err.items(): print('  %-45s %.2e' % (k, v))
print('info: edges (x,y) with 4|<g_x|Eg_y>|^2 > u_x u_y in general realizations: %d of %d' % (viol_info, pairs_info))
