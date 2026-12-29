# entry 9 checks.
# (A) block form of Lemma 1.1 (any d, equality iff the pair (Y,Z) has no sectors/cap/complement, e.g. d = 19):
#     for x in X: u_x = 1 - 9c_x >= sum_j (2k_j+1)^2 |<p_j|g_x>|^2 + (2k_j-1)^2 |<m_j|g_x>|^2, (k_j,p_j,m_j) = blocks of (Y,Z);
#     and the exact version with the remaining invariant pieces (sectors 1/4, cap 9/4, rest 1/4, times 4).
# (B) Hall mass inequality (any pair, any d): m_X(R) <= m_Y(N_Y(R)) for all R subset X with |R| <= 2, strict
#     when N_Y(R) != Y and S_X cap S_Y = C psi.
import os, sys, itertools
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
from pair_intersection import pair_blocks

def run(R):
    R = fix_phases(R)
    G = R.V.conj().T @ R.V
    s = (R.V.conj().T @ R.psi).real; c = s ** 2
    adj = np.abs(G) > 1e-9; np.fill_diagonal(adj, False)
    worstA, worst_exact, hall = -1e9, 0.0, -1e9
    for k in range(3):
        for l in range(3):
            if k >= l: continue
            m = 3 - k - l
            kap, p, mm, cap, secX = pair_blocks(R, k, l)
            kap = np.asarray(kap)
            for x in R.I[m]:
                if c[x] < 1e-12: continue
                g = R.V[:, x]
                pi = np.abs(p.conj().T @ g) ** 2 if len(kap) else np.zeros(0)
                mu = np.abs(mm.conj().T @ g) ** 2 if len(kap) else np.zeros(0)
                rhs = np.sum((2 * kap + 1) ** 2 * pi + (2 * kap - 1) ** 2 * mu)
                u = 1 - 9 * c[x]
                worstA = max(worstA, rhs - u)
                # exact: 4||E g||^2 computed directly vs blocks + (B'+C')-invariant remainder
                Eg = R.E @ g
                Mk = R.Pi[k] - R.P; Ml = R.Pi[l] - R.P
                w = g - s[x] * R.psi
                T = Mk + Ml - 0.5 * np.eye(R.D)          # E g = (Y' + Z' - 1/2) w on psi^perp
                worst_exact = max(worst_exact, np.linalg.norm(Eg - T @ w))
    for k in range(3):
        for l in range(3):
            if k == l: continue
            for r in (1, 2):
                for Rset in itertools.combinations(R.I[k], r):
                    N = [y for y in R.I[l] if adj[list(Rset), y].any()]
                    if len(N) == len(R.I[l]): continue
                    hall = max(hall, c[list(Rset)].sum() - c[N].sum())
    return worstA, worst_exact, hall

for R in base_realizations() + extra_realizations() + split_realizations():
    a, e, h = run(R)
    print("%-48s max(blockRHS - u) %+.2e   ||Eg-(Y'+Z'-1/2)w|| %.1e   max m(R)-m(N(R)) %+.3f" % (R.name[:48], a, e, h))
