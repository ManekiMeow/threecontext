"""General (non-aligned) facts used inside the aligned2 proofs, tested on genuine realizations (rlz.py: base, extra
(complex blow-ups, degenerate), split): (G1) <x|Pi_W|y> = 0 on X-Y edges; (G2) G_XY = 0 on N_X(w) x N_Y(w);
(G3) sum_{x in N_X(w)} s_x <x|w> = s_w; (G4) Phi = [<x|R_W|y>] contraction with Phi s_Y = s_X; Theorem 3.53(a) slack."""
import sys; sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
from rlz import base_realizations, extra_realizations, split_realizations
import numpy as np, itertools
tol = 1e-9; worst = 0.0; cnt = 0
for R in base_realizations() + extra_realizations() + split_realizations():
    G = R.V.conj().T @ R.V; s = np.sqrt(R.c); e = 0.0
    for (X, Y) in itertools.permutations(range(3), 2):
        W = 3 - X - Y; IX, IY, IW = R.I[X], R.I[Y], R.I[W]
        T = R.V[:, IX].conj().T @ R.Pi[W] @ R.V[:, IY]; Gxy = G[np.ix_(IX, IY)]
        e = max(e, np.abs(T[np.abs(Gxy) > tol]).max() if (np.abs(Gxy) > tol).any() else 0)
        for w in IW:
            NX = [i for i, x in enumerate(IX) if abs(G[x, w]) > tol]; NY = [j for j, y in enumerate(IY) if abs(G[y, w]) > tol]
            if NX and NY: e = max(e, np.abs(Gxy[np.ix_(NX, NY)]).max())
            e = max(e, abs(sum(s[IX[i]] * G[IX[i], w] for i in NX) - s[w]))
        RW = 2 * R.Pi[W] - np.eye(R.D); Phi = R.V[:, IX].conj().T @ RW @ R.V[:, IY]
        e = max(e, np.abs(Phi @ s[IY] - s[IX]).max(), max(0, np.linalg.norm(Phi, 2) - 1))
    worst = max(worst, e); cnt += 1
    print("%-55s err %.1e" % (R.name, e))
print("worst over %d realizations: %.2e" % (cnt, worst))
