"""Referee (verify-d19c): (1) UNC-A / UNC-COUNT on the rlz.py realizations (hypotheses are rarely met there, so this is
a consistency test): pairs with u + u' <= 9/200 must have Re<g_x|Pi_Y|g_x'> > 0; for every 10-event context A, a in A,
Y: U = 9c_a = Sum_{A-a} u, e = number of Y-uncovered pairs of A - a, and e >= 1 => U >= R_e(U); the combinatorial
inequality Sum d_x^2 <= e(e+1).  (2) the primal optimum of the local SDP (sdp_unc.py) re-solved with SCS as well, and
the CLARABEL primal checked for feasibility."""
import os, sys, io, contextlib, itertools
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import rlz
def A(u):
    om = np.sqrt((8 + u)/9); eta = np.sqrt(max(u, 0))/2
    return np.sqrt(om**2 + om*eta - eta**2 + 2*eta*np.sqrt(0.75*om**2 + om*eta - eta**2))
def R(e, U): return e/(e + 1)*(1 - U)/(9*A(U)**2)
Rs = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations()
nsmall = 0; minov = np.inf; ncount = 0; viol = 0; worst = np.inf; sq = 0
for Rr in Rs:
    V = Rr.V; psi = Rr.psi
    Pis = [V[:, I] @ V[:, I].conj().T for I in Rr.I]
    G = V.conj().T @ V; adj = np.abs(G) > 1e-9; np.fill_diagonal(adj, False)
    c = np.abs(V.conj().T @ psi)**2; u = 1 - 9*c
    for kx in range(3):
        for ky in range(3):
            if ky == kx: continue
            I = Rr.I[kx]
            for x, xp in itertools.combinations(I, 2):
                if u[x] + u[xp] <= 9/200:
                    nsmall += 1; minov = min(minov, (V[:, x].conj() @ Pis[ky] @ V[:, xp]).real)
            if len(I) == 10:
                for a in I:
                    rest = [x for x in I if x != a]; U = 9*c[a]
                    assert abs(U - u[rest].sum()) < 1e-9
                    unc = [(x, xp) for x, xp in itertools.combinations(rest, 2)
                           if not any(adj[x, y] and adj[xp, y] for y in Rr.I[ky])]
                    e = len(unc); ncount += 1
                    if e >= 1:
                        worst = min(worst, U - R(e, U)); viol += U < R(e, U)
                        dd = {}
                        for x, xp in unc: dd[x] = dd.get(x, 0) + 1; dd[xp] = dd.get(xp, 0) + 1
                        sq = max(sq, sum(v*v for v in dd.values()) - e*(e + 1))
print("UNC-A: %d (pair, Y) cases with u + u' <= 9/200, min Re<g|Pi_Y|g'> = %.4f (> 0 required)" % (nsmall, minov))
print("UNC-COUNT: %d (A, a, Y) cases; violations of U >= R_e(U): %d ; min U - R_e(U) = %.4f ; max Sum d^2 - e(e+1) = %d"
      % (ncount, viol, worst, sq))
# random graphs: Sum d_x^2 <= e(e+1)
rng = np.random.default_rng(3); bad = 0
for t in range(20000):
    n = rng.integers(2, 10); p = rng.random()
    E_ = [(i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < p]
    if not E_: continue
    deg = np.zeros(n, int)
    for i, j in E_: deg[i] += 1; deg[j] += 1
    bad += (deg**2).sum() > len(E_)*(len(E_) + 1)
print("random graphs: Sum d^2 > e(e+1) in %d of 20000" % bad)
# (2) SDP primal
import cvxpy as cp
with contextlib.redirect_stdout(io.StringIO()):
    sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round8/d19c'); from cert_unc import CON
for solver in ("CLARABEL", "SCS"):
    Gv = cp.Variable((7, 7), symmetric=True)
    cons = [Gv >> 0, Gv[0, 0] == 1] + [sum(v*Gv[i, j] for (i, j), v in A_.items()) == 0 for A_ in CON]
    pr = cp.Problem(cp.Maximize(Gv[1, 1] + Gv[2, 2]), cons)
    kw = dict(eps=1e-9, max_iters=200000) if solver == "SCS" else {}
    pr.solve(solver=solver, **kw)
    Gm = Gv.value; res = max(abs(sum(v*Gm[i, j] for (i, j), v in A_.items())) for A_ in CON)
    print("%s: max c + c' = %.7f ; primal min eig %.2e ; max relation residual %.1e ; c, c' = %.6f, %.6f"
          % (solver, pr.value, np.linalg.eigvalsh(Gm).min(), res, Gm[1, 1], Gm[2, 2]))
