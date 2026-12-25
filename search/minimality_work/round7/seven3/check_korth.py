"""seven3: event-level check of the general form behind SEV3-KORTH on all test realizations: for contexts W != X and
a, b in W (c > 0):  <g_a|Pi_X|g_b> = sum_{x in N_X(a) cap N_X(b)} (3 s_a s_x + 2<E g_a|g_x>)(3 s_b s_x + 2<g_x|E g_b>),
i.e. the edge formula O_ax = 3 s_a s_x + 2<E g_a|g_x> on every W-X edge (triangle-freeness) summed over common
neighbours.  (The seven-plane reduction E g_a = E zeta_a cannot be tested: no test realization has seven planes.)"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
eedge = 0.; egram = 0.; npairs = 0
for R in base_realizations() + extra_realizations() + split_realizations():
    R = fix_phases(R); G = R.V.conj().T @ R.V; adj = np.abs(G) > 1e-9; EV = R.E @ R.V
    for w in range(3):
        for x in range(3):
            if x == w: continue
            W = [a for a in R.I[w] if R.c[a] > 1e-12]; X = list(R.I[x])
            s = np.sqrt(np.maximum(R.c, 0))
            F = 3 * np.outer(s[W], s[X]) + 2 * (EV[:, W].conj().T @ R.V[:, X])     # edge-formula values
            A = adj[np.ix_(W, X)]
            eedge = max(eedge, np.abs((F - G[np.ix_(W, X)])[A]).max())
            Fe = F * A
            PiX = R.V[:, X] @ R.V[:, X].conj().T
            egram = max(egram, np.abs(Fe @ Fe.conj().T - R.V[:, W].conj().T @ PiX @ R.V[:, W]).max()); npairs += 1
print("ordered context pairs:", npairs)
print("max |edge formula - <g_a|g_x>| over all edges = %.1e" % eedge)
print("max |sum over common neighbours of edge-formula products - <g_a|Pi_X|g_b>| = %.1e" % egram)
