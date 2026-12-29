# Referee check for GLOBAL-ID (all six orderings) and its split claims.
#   I_C - Y_BC^* Y_BC = D^* (I_A - Y_AB Y_AB^*)^+ D + Gram(P_perp g_c),  D = Y_AC - Y_AB Y_BC, perp = (S_A+S_B)^perp
# Also: Hadamard split of D (Y_AB Y_BC vanishes on A-C edges), and for split / blow-up realizations the structure
# of the perp-Gram term (rank, support, entries vs. the split coefficients).
# Also the O2 consequence: diag form ||D_c||^2 <= 1 - ||Pi_B g_c||^2 with ||D_c||^2 = ||Pi_A g_c||^2 + ||Pi_A Pi_B g_c||^2.
import os, sys, itertools
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import warnings; warnings.filterwarnings("ignore")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases

W = dict(err=0, had=0, o2=-9, o2eq=0)
for R in base_realizations() + extra_realizations() + split_realizations():
    R = fix_phases(R)
    G = R.V.conj().T @ R.V
    rep = []
    for (A, B, C) in itertools.permutations(range(3)):
        IA, IB, IC = list(R.I[A]), list(R.I[B]), list(R.I[C])
        Yab, Ybc, Yac = G[np.ix_(IA, IB)], G[np.ix_(IB, IC)], G[np.ix_(IA, IC)]
        D = Yac - Yab @ Ybc
        M = np.eye(len(IA)) - Yab @ Yab.conj().T
        lhs = np.eye(len(IC)) - Ybc.conj().T @ Ybc
        rhs = D.conj().T @ np.linalg.pinv(M, rcond=1e-10, hermitian=True) @ D
        U, sv, _ = np.linalg.svd(R.V[:, IA + IB], full_matrices=False); Q = U[:, sv > 1e-9]
        perp = R.V[:, IC] - Q @ (Q.conj().T @ R.V[:, IC])
        Gp = perp.conj().T @ perp
        W['err'] = max(W['err'], np.abs(lhs - rhs - Gp).max())
        adj = np.abs(Yac) > 1e-9
        if adj.any(): W['had'] = max(W['had'], np.abs((Yab @ Ybc)[adj]).max())
        # O2 consequence per C-event
        PiA, PiB = R.Pi[A], R.Pi[B]
        for j, cidx in enumerate(IC):
            g = R.V[:, cidx]
            nD = np.linalg.norm(D[:, j]) ** 2
            o2rhs = 1 - np.linalg.norm(PiB @ g) ** 2
            W['o2'] = max(W['o2'], nD - o2rhs)
            W['o2eq'] = max(W['o2eq'], abs(nD - np.linalg.norm(PiA @ g) ** 2 - np.linalg.norm(PiA @ PiB @ g) ** 2))
        ev = np.linalg.eigvalsh((Gp + Gp.conj().T) / 2)
        rk = int((ev > 1e-10).sum())
        if rk:
            supp = [IC[i] for i in range(len(IC)) if np.linalg.norm(Gp[i]) > 1e-10]
            rep.append("%d%d%d: dim(SA+SB)=%d, perp-Gram rank %d on %s" % (A, B, C, Q.shape[1], rk, supp))
    print("%-38s d=%2d  %s" % (R.name[:38], R.D, " | ".join(rep) if rep else "perp-Gram = 0 in all six orderings"))
print("GLOBAL-ID max err (all 6 orderings, 21 realizations) %.1e ; Hadamard split max|(Y_AB Y_BC)_ac| on A-C edges %.1e" % (W['err'], W['had']))
print("O2 consequence: max(||D_c||^2 - (1-||Pi_B g_c||^2)) %+.2e ; ||D_c||^2 = ||Pi_A g||^2 + ||Pi_A Pi_B g||^2 err %.1e" % (W['o2'], W['o2eq']))

# explicit twin block in a split (10,10,11)-type situation: split C-event u of a realization R with coefficients a, b
from rlz import split, h33
H = fix_phases(h33())
for (a, uidx) in [(0.6, H.I[2][0]), (0.3 + 0.4j, H.I[2][5])]:
    S = split(H, uidx, a)
    S = fix_phases(S)
    b = np.sqrt(1 - abs(a) ** 2)
    G = S.V.conj().T @ S.V
    A, B, C = 0, 1, 2
    IA, IB, IC = list(S.I[A]), list(S.I[B]), list(S.I[C])
    U, sv, _ = np.linalg.svd(S.V[:, IA + IB], full_matrices=False); Q = U[:, sv > 1e-9]
    perp = S.V[:, IC] - Q @ (Q.conj().T @ S.V[:, IC]); Gp = perp.conj().T @ perp
    tw = [i for i in range(len(IC)) if np.linalg.norm(Gp[i]) > 1e-10]
    print("split of C-event with a =", a, ": twin positions", [IC[i] for i in tw], "\n block (phase-fixed vectors):\n", np.round(Gp[np.ix_(tw, tw)], 6),
          "\n |b|^2 = %.4f, |a|^2 = %.4f, |ab| = %.4f, det = %.1e" % (b ** 2, abs(a) ** 2, abs(a * b), np.linalg.det(Gp[np.ix_(tw, tw)]).real))
