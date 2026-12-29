# entry 10 check: global identity (valid whenever S_C is contained in S_A + S_B, e.g. d = 19):
#   I - Y_BC^* Y_BC = D^* (I - Y_AB Y_AB^*)^+ D,   D = Y_AC - Y_AB Y_BC,
# with D = Y_AC on A-C edges and D = -Y_AB Y_BC on A-C non-edges (Hadamard split).  In general (any d) the
# difference LHS - RHS = Gram of the components of the C-events orthogonal to S_A + S_B (PSD).
import os, sys, itertools
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases

for R in base_realizations() + extra_realizations() + split_realizations():
    R = fix_phases(R)
    G = R.V.conj().T @ R.V
    out = []
    for (A, B, C) in itertools.permutations(range(3)):
        IA, IB, IC = list(R.I[A]), list(R.I[B]), list(R.I[C])
        Yab = G[np.ix_(IA, IB)]; Ybc = G[np.ix_(IB, IC)]; Yac = G[np.ix_(IA, IC)]
        D = Yac - Yab @ Ybc
        lhs = np.eye(len(IC)) - Ybc.conj().T @ Ybc
        rhs = D.conj().T @ np.linalg.pinv(np.eye(len(IA)) - Yab @ Yab.conj().T, rcond=1e-10) @ D
        VAB = R.V[:, list(IA) + list(IB)]; Q, sv, _ = np.linalg.svd(VAB, full_matrices=False); Q = Q[:, sv > 1e-9]
        perp = R.V[:, IC] - Q @ (Q.conj().T @ R.V[:, IC])
        gperp = perp.conj().T @ perp
        span = Q.shape[1]
        err = np.abs(lhs - rhs - gperp).max()
        # Hadamard split of D
        adj = np.abs(Yac) > 1e-9
        split_err = max(np.abs((Yab @ Ybc)[adj]).max() if adj.any() else 0, 0)
        out.append("%d%d%d dim(SA+SB)=%d/%d err %.0e" % (A, B, C, span, R.D, err))
    print("%-40s %s" % (R.name[:40], "; ".join(out[:3])))
