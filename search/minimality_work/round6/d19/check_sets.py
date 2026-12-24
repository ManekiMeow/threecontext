"""(1) ORD-FORM for sets: v_R = P_R psi, v_S = P_S psi, R, S disjoint subsets of X, m = c(R), m' = c(S), w = v - m psi, h = E w, v' = D w:
    <v_R|Pi_Y Pi_Z|v_S> = (9/8) m m' + <h|h'>/2 - (<h|Dw'> - <Dw|h'>)/4;   ||h||^2 <= m(1-m)/4,  ||Dw||^2 = ||w||^2/2 + <w|E|w> - (||h||^2 - ||w||^2/4) ...
(2) no ordered path R - Y - Z - S  =>  8 m m' + m + m' <= 1.
(3) nine rigid events: PINT reads sum c_b^2 <= 1/12 (H33 contexts: equality).
(4) dichotomy / domination: N_Y(x) subset N_Y(x') => no path x - Y - Z - x'."""
import os, sys, itertools
os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
rng = np.random.default_rng(11); e1 = 0; n1 = 0; m2 = 9; n2 = 0; eb = -9; dom = 0; viol = 0
for R0 in base_realizations() + extra_realizations() + split_realizations():
    fix_phases(R0); V = R0.V; d = R0.D; G = V.conj().T @ V; adj = np.abs(G) > 1e-9; s = (V.conj().T @ R0.psi).real; c = s**2; psi = R0.psi
    P = np.outer(psi, psi.conj()); E = sum(R0.Pi) - 1.5*np.eye(d) - 1.5*P
    for X, Y, Z in itertools.permutations(range(3)):
        I = np.array(R0.I[X]); D = R0.Pi[Y] - R0.Pi[Z]; YZ = R0.Pi[Y] @ R0.Pi[Z]
        pth = adj[np.ix_(I, R0.I[Y])].astype(int) @ adj[np.ix_(R0.I[Y], R0.I[Z])].astype(int) @ adj[np.ix_(R0.I[Z], I)].astype(int)
        for _ in range(25):
            q = rng.permutation(len(I)); r = rng.integers(1, 4); t = rng.integers(1, 5); A = I[q[:r]]; B = I[q[r:r+t]]
            va = V[:, A] @ s[A]; vb = V[:, B] @ s[B]; ma, mb = c[A].sum(), c[B].sum(); wa, wb = va - ma*psi, vb - mb*psi
            ha, hb = E @ wa, E @ wb; f = 9/8*ma*mb + np.vdot(ha, hb)/2 - (np.vdot(ha, D @ wb) - np.vdot(D @ wa, hb))/4
            e1 = max(e1, abs(f - np.vdot(va, YZ @ vb))); n1 += 1; eb = max(eb, np.vdot(ha, ha).real - ma*(1-ma)/4)
        for r in (1, 2, 3):
            for A in itertools.combinations(range(len(I)), r):
                S = [j for j in range(len(I)) if j not in A and not pth[list(A), j].any()]
                if S: ma, mb = c[I[list(A)]].sum(), c[I[S]].sum(); m2 = min(m2, 1 - ma - mb - 8*ma*mb); n2 += 1
        NY = adj[np.ix_(I, R0.I[Y])]
        for i in range(len(I)):
            for j in range(len(I)):
                if i != j and not (NY[i] & ~NY[j]).any(): dom += 1; viol += pth[i, j] > 0
        cy = c[R0.I[Y]]
        if len(I) == 9 and np.all(np.abs(c[I] - 1/9) < 1e-9): print("nine rigid events, other context %d events: 1/12 - sum c^2 = %.2e" % (len(cy), 1/12 - np.sum(cy**2)))
print("(1) %d pairs of sets: formula err %.1e, max(||E w||^2 - m(1-m)/4) = %.1e" % (n1, e1, eb))
print("(2) %d set pairs without ordered path: min slack %.4f" % (n2, m2)); print("(4) dominated ordered pairs %d, with a path %d" % (dom, viol))
