"""Check of the identity behind R1-DD on all rank-one 10-event contexts A of the test realizations:
for a != a' in A:  <g_a|(Pi_B + Pi_C)|g_a'> = (3/2) s_a s_a' + mu conj(lambda_a) lambda_a',  mu = <l|E|l> = <l|h>, |mu| <= 1/2,
(Pi_A h = mu l), u_a = |lambda_a|^2, and on doubly uncovered pairs conj(r_a) r_a' = -3/(2 mu)."""
import sys, os
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations
err = 0; errPh = 0; errU = 0; ndd = 0; errdd = 0; nr1 = 0; mus = []
for R in base_realizations() + extra_realizations() + split_realizations():
    s = np.sqrt(R.c); E = R.E
    for A in range(3):
        IA = R.I[A]
        if len(IA) != 10: continue
        Om = 4 * E @ R.Pi[A] @ E
        if np.sum(np.linalg.eigvalsh((Om + Om.conj().T) / 2) > 1e-8) != 1: continue
        nr1 += 1
        U_, S_, Vh = np.linalg.svd(E @ R.Pi[A]); h = U_[:, 0] * S_[0]; l = Vh[0].conj()
        mu = np.vdot(l, h); mus.append(mu)
        errPh = max(errPh, np.abs(R.Pi[A] @ h - mu * l).max(), abs(np.linalg.norm(h) - 0.5))
        B, C = [X for X in range(3) if X != A]
        Q = R.Pi[B] + R.Pi[C]
        lam = np.array([np.vdot(l, R.V[:, a]) for a in IA])
        errU = max(errU, np.abs(np.abs(lam) ** 2 - (1 - 9 * R.c[IA])).max())
        for i, a in enumerate(IA):
            for j, a2 in enumerate(IA):
                if i == j: continue
                lhs = np.vdot(R.V[:, a], Q @ R.V[:, a2])
                rhs = 1.5 * s[a] * s[a2] + mu * np.conj(lam[i]) * lam[j]
                err = max(err, abs(lhs - rhs))
                if abs(lhs) < 1e-9:
                    ndd += 1; errdd = max(errdd, abs(np.conj(lam[i] / s[a]) * lam[j] / s[a2] + 1.5 / mu))
print("rank-one 10-event contexts:", nr1, " mu values:", np.round(np.real(mus), 4))
print("identity err %.1e, Pi_A h = mu l and ||h|| = 1/2 err %.1e, u = |lambda|^2 err %.1e" % (err, errPh, errU))
print("doubly uncovered ordered pairs:", ndd, " err of rbar r' = -3/(2mu): %.1e" % errdd)
