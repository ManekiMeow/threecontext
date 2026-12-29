"""Referee check of GEN-3PATH (both expansions), on all 22 test realizations of rlz.py, all 6 orders.
X_ab = <a|Pi_Y Pi_Z|b> = sum_{z in N_Z(b)-N_Z(a)} <a|Pi_Y|z><z|b> = sum_{y in N_Y(a)-N_Y(b)} <a|y><y|Pi_Z|b>.
Also: X_ab = 0 when N_Z(b) <= N_Z(a) or N_Y(a) <= N_Y(b) (count both kinds separately), X_aa = 0.
Also checks the 'every 3-path a~y~z~b has y notin N_Y(b), z notin N_Z(a)' (triangle-freeness) combinatorially."""
import os, sys, itertools
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, check_real

def orthproj(V):
    U, s, Wh = np.linalg.svd(V, full_matrices=False); U = U[:, s > 1e-10]; return U @ U.conj().T

tot = 0
for R in base_realizations() + extra_realizations() + split_realizations():
    err0, tri = check_real(R)
    G = R.V.conj().T @ R.V
    adj = np.abs(G) > 1e-9
    w1 = w2 = wd = wdiag = 0.0; nz = ny = 0; badpath = 0
    for (ka, ky, kz) in itertools.permutations(range(3)):
        IA, IY, IZ = R.I[ka], R.I[ky], R.I[kz]
        PY = orthproj(R.V[:, IY]); PZ = orthproj(R.V[:, IZ])
        for a in IA:
            wdiag = max(wdiag, abs(R.V[:, a].conj() @ PY @ PZ @ R.V[:, a]))
            NYa = set(y for y in IY if adj[a, y]); NZa = set(z for z in IZ if adj[a, z])
            for b in IA:
                if a == b: continue
                NYb = set(y for y in IY if adj[b, y]); NZb = set(z for z in IZ if adj[b, z])
                X = R.V[:, a].conj() @ PY @ PZ @ R.V[:, b]
                s1 = sum((R.V[:, a].conj() @ PY @ R.V[:, z]) * G[z, b] for z in NZb - NZa)
                s2 = sum(G[a, y] * (R.V[:, y].conj() @ PZ @ R.V[:, b]) for y in NYa - NYb)
                w1 = max(w1, abs(X - s1)); w2 = max(w2, abs(X - s2))
                if NZb <= NZa: nz += 1; wd = max(wd, abs(X))
                if NYa <= NYb: ny += 1; wd = max(wd, abs(X))
                for y in NYa:
                    for z in IZ:
                        if adj[y, z] and adj[z, b] and (adj[y, b] or adj[z, a]): badpath += 1
    tot += 1
    print("%-44s ctx/psi err %.0e tri %d | X_aa %.0e | Z-exp %.1e Y-exp %.1e | dominated Z:%3d Y:%3d max|X| %.0e | badpaths %d" % (
        R.name[:44], err0, tri, wdiag, w1, w2, nz, ny, wd, badpath))
print("realizations:", tot)
