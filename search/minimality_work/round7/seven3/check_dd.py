"""seven3: check of SEV3-DD on all test realizations: for every context A (all c_A > 0), pairs a != b with no common
neighbour in either other context ('doubly uncovered') have <g_a|E|g_b> = -(3/2)s_a s_b, and
(9/4) sum_{ordered DD pairs} c_a c_b + sum_a |<g_a|E|g_a>|^2 <= ||Pi_A E Pi_A||_F^2 <= sum_a ||E g_a||^2 = (|A| - 9)/4.
Also the CD form: (3/2) s^T V s <= ||P V P|| tr|Pi_A E Pi_A| for V = (ss^T) o A_DD."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
nctx = 0; nDD = 0; err = 0.; slack = 9.; slack_cd = 9.; tight = []
for R in base_realizations() + extra_realizations() + split_realizations():
    R = fix_phases(R); G = R.V.conj().T @ R.V; adj = np.abs(G) > 1e-9
    for k in range(3):
        A = list(R.I[k])
        if R.c[A].min() < 1e-12: continue
        s = np.sqrt(R.c[A]); c = R.c[A]; n = len(A); VA = R.V[:, A]
        others = [x for x in range(3) if x != k]
        cov = np.zeros((n, n), dtype=bool)
        for X in others:
            N = adj[np.ix_(A, R.I[X])].astype(int); cov |= (N @ N.T > 0)
        DD = ~cov; np.fill_diagonal(DD, False)
        EA = VA.conj().T @ R.E @ VA; EA = (EA + EA.conj().T) / 2
        nctx += 1; nDD += DD.sum() // 2
        if DD.any(): err = max(err, np.abs((EA + 1.5 * np.outer(s, s))[DD]).max())
        fro = (np.abs(EA) ** 2).sum(); bound = (n - 9) / 4
        lhs = 2.25 * (np.outer(c, c) * DD).sum() + (np.abs(np.diag(EA)) ** 2).sum()
        slack = min(slack, fro - lhs, bound - fro + 1e-15)
        if DD.any():
            V = np.outer(s, s) * DD; P = np.eye(n) - np.outer(s, s)
            slack_cd = min(slack_cd, np.abs(np.linalg.eigvalsh(P @ V @ P)).max() * np.abs(np.linalg.eigvalsh(EA)).sum() - 1.5 * s @ V @ s)
            tight.append((round(bound - 2.25 * (np.outer(c, c) * DD).sum(), 4), R.name[:40], n, int(DD.sum() // 2)))
print("contexts:", nctx, " doubly uncovered pairs in total:", nDD)
print("max |<g_a|E|g_b> + (3/2)s_a s_b| on DD pairs = %.2e" % err)
print("min slack of the two Frobenius inequalities = %.2e (>= 0 up to rounding)" % slack)
print("min slack of the CD form = %.2e" % slack_cd)
print("smallest gaps (|A|-9)/4 - (9/4) sum_DD c c :", sorted(tight)[:5])
