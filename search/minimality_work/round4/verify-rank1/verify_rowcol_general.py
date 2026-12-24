"""General-rank forms of RK1-ID (c), (d) (referee's derivation): for every context A, other context X, a in A, x in X:
  row:  3c_a(1 - 3f_X(a)) = 2<g_a|Pi_X E|g_a> - 4 sum_{x in N_X(a)} |<g_x|E g_a>|^2
  col:  3c_x(1 - 3f_A(x)) = 2<g_x|Pi_A E|g_x> - 4 sum_{a in N_A(x)} |<g_a|E g_x>|^2
(both right-hand sides real). For rank-one Omega they reduce to RK1-ID (c), (d), since 2<g_a|Pi_X E g_a> =
lam_a <g_a|v2> = nu|lam_a|^2 + lam_a<g_a|kappa> and 2<g_x|Pi_A E g_x> = <v2|g_x><g_x|v1>. Tested on all contexts
(rank up to 29, where the analogues of the kappa- and w-terms are non-zero)."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
worst_r = worst_c = worst_im = 0.0; nterm = 0
for R in [fix_phases(R) for R in base_realizations() + extra_realizations() + split_realizations()]:
    G = R.V.conj().T @ R.V; adj = np.abs(G) > 1e-9; np.fill_diagonal(adj, False); E = R.E
    EV = E @ R.V; M = R.V.conj().T @ EV          # M[x, a] = <g_x|E g_a>
    er = ec = 0.0
    for k in range(3):
        for X in range(3):
            if X == k: continue
            A, XI = R.I[k], R.I[X]
            PX, PA = R.Pi[X], R.Pi[k]
            for a in A:
                N = XI[adj[a, XI]]
                lhs = 3 * R.c[a] * (1 - 3 * R.c[N].sum())
                t = 2 * (R.V[:, a].conj() @ PX @ EV[:, a])
                rhs = t - 4 * (np.abs(M[N, a]) ** 2).sum()
                er = max(er, abs(lhs - rhs)); worst_im = max(worst_im, abs(t.imag)); nterm = max(nterm, abs(t))
            for x in XI:
                N = A[adj[x, A]]
                lhs = 3 * R.c[x] * (1 - 3 * R.c[N].sum())
                t = 2 * (R.V[:, x].conj() @ PA @ EV[:, x])
                rhs = t - 4 * (np.abs(M[N, x]) ** 2).sum()
                ec = max(ec, abs(lhs - rhs)); worst_im = max(worst_im, abs(t.imag))
    worst_r, worst_c = max(worst_r, er), max(worst_c, ec)
    print("%-45s row %.1e col %.1e" % (R.name[:45], er, ec))
print("worst row %.1e col %.1e, max |Im 2<g|Pi E|g>| %.1e, max |2<g_a|Pi_X E g_a>| %.3f" % (worst_r, worst_c, worst_im, nterm))
