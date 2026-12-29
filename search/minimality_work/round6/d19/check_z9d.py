"""Z9(d) on test realizations: Z = Y_XY - Y_XW Y_WY equals Y_XY on X-Y edges and -sum_w Y_xw Y_wy on non-edges; it vanishes on pairs at distance >= 3.
FAR(b) numerics: admissible far blocks (r, s) in two 10-event contexts without rigid events."""
import os, sys, itertools
os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
e1 = e2 = e3 = 0; m = 0
for R in base_realizations() + extra_realizations() + split_realizations():
    fix_phases(R); V = R.V; G = V.conj().T @ V; adj = np.abs(G) > 1e-9
    for X, Y, W in itertools.permutations(range(3)):
        IX, IY, IW = map(np.array, (R.I[X], R.I[Y], R.I[W])); Yxy = G[np.ix_(IX, IY)]; C = G[np.ix_(IX, IW)] @ G[np.ix_(IW, IY)]
        Z = V[:, IX].conj().T @ (np.eye(R.D) - R.Pi[W]) @ V[:, IY]; ed = adj[np.ix_(IX, IY)]
        cn = (adj[np.ix_(IX, IW)].astype(int) @ adj[np.ix_(IW, IY)].astype(int)) > 0
        e1 = max(e1, np.abs((Z - Yxy)[ed]).max()); e2 = max(e2, np.abs((Z + C)[~ed]).max() if (~ed).any() else 0)
        far = ~ed & ~cn; m += far.sum(); e3 = max(e3, np.abs(Z[far]).max() if far.any() else 0)
print("Z = Y on edges %.1e; Z = -Y_XW Y_WY on non-edges %.1e; Z = 0 on %d far pairs %.1e" % (e1, e2, m, e3))
print("maximal s for r = 1..9:", {r: max(s for s in range(1, 10) if 8*(r-1)*(s-1) + 9*(r+s-2) < 81) for r in range(1, 10)})
