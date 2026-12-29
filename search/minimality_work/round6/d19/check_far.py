"""Checks of three hand-proved inequalities of round6/d19 on the 21 test realizations.
FAR : for an event x and a context K, the K-mass of the events at distance >= 3 from x in H is <= u_x = 1 - 9c_x
      (K = own context: events x' != x without common neighbour).
FAR2: sets R in X, S in K (disjoint) with all pairs at distance >= 3: 8 m_R m_S + m_R + m_S <= 1.
COV : contexts A, B: sum over ordered b != b' without common A-neighbour of c_b c_b' <= (16/9)[ tr((B'A'B' - B'/4)^2) - sum_b (p_b - 1/4 - 3c_b/4)^2 ].
PINT: sum_{b != b'} c_b c_b' |N_A(b) cap N_A(b')| >= 1 + sum p_b^2 - 2 sum c_b p_b - tr((B'A'B')^2),  p_b = ||Pi_A g_b||^2;
      equality iff two events of B with a common A-neighbour have exactly one and <g_b|Pi_A|g_b'> = s_b s_b'."""
import os, sys, itertools
os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
rng = np.random.default_rng(5)
mfar = 9; mfar2 = 9; mcov = 9; mpint = 9; nf = 0; nz = 0; eqP = []
for R in base_realizations() + extra_realizations() + split_realizations():
    fix_phases(R); V = R.V; d = R.D; G = V.conj().T @ V; adj = np.abs(G) > 1e-9; s = (V.conj().T @ R.psi).real; c = s**2
    n = V.shape[1]; adj = adj & ~np.eye(n, dtype=bool); two = (adj.astype(int) @ adj.astype(int)) > 0
    near = adj | two | np.eye(n, dtype=bool)
    P = np.outer(R.psi, R.psi.conj())
    for x in range(n):
        for K in range(3):
            I = np.array(R.I[K]); far = I[~near[x, I]]; m = c[far].sum(); nf += 1; nz += len(far) > 0
            mfar = min(mfar, 1 - 9*c[x] - m)
    for X in range(3):
        for K in range(3):
            I = np.array(R.I[X]); J = np.array(R.I[K])
            for _ in range(60):
                T = rng.choice(I, rng.integers(1, 4), replace=False)
                S = np.array([y for y in J if (not near[T, y].any())], dtype=int)
                if len(S): a, b = c[T].sum(), c[S].sum(); mfar2 = min(mfar2, 1 - a - b - 8*a*b)
    for A, B in itertools.permutations(range(3), 2):
        I = np.array(R.I[B]); W = V[:, I]; X = W.conj().T @ R.Pi[A] @ W; p = np.real(np.diag(X)); cb = c[I]; sb = s[I]
        Bp = R.Pi[B] - P; T = Bp @ R.Pi[A] @ Bp; D2 = np.trace((T - Bp/4) @ (T - Bp/4)).real; T2 = np.trace(T @ T).real
        N = adj[np.ix_(R.I[A], I)].astype(int); nb = N.T @ N; off = ~np.eye(len(I), dtype=bool)
        w = np.outer(cb, cb)
        lhs = w[off & (nb == 0)].sum(); mcov = min(mcov, 16/9*(D2 - np.sum((p - .25 - .75*cb)**2)) - lhs)
        sl = (w*nb)[off].sum() - (1 + np.sum(p**2) - 2*np.sum(cb*p) - T2); mpint = min(mpint, sl)
        pos = off & (nb > 0) & (w > 1e-14)
        q = np.sum(w[pos]*(np.abs(X[pos]/np.sqrt(w[pos]) - 1)**2 + nb[pos] - 1)); eqP.append(abs(q - sl))
print("FAR : %d (event, context) pairs, %d with a non-empty far set, min slack %.2e" % (nf, nz, mfar))
print("FAR2: min slack %.2e" % mfar2)
print("COV : min slack %.2e" % mcov)
print("PINT: min slack %.2e; slack = sum over intersecting pairs c c'(|x-1|^2 + n - 1) to %.1e" % (mpint, max(eqP)))
