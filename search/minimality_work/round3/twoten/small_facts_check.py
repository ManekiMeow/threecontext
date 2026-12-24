"""Entry 6 checks.  F1: #components of each pair support <= dim(S_X cap S_Y), no isolated vertices.
F3: if N_Y(a) = {b} then <g_a|g_b> = s_a/s_b (up to phase) and c_a <= c_b(1-9c_b)/(1-3c_b)^2 <= 1/24."""
from lib import *
import numpy as np
from scipy.sparse.csgraph import connected_components
from sector_check import orth

for R in all_examples():
    A = adjacency(R); bases = [orth(R.V[:, I]) for I in R.I]
    out = []
    for x in range(3):
        for y in range(x + 1, 3):
            I, J = R.I[x], R.I[y]
            sub = A[np.ix_(I + J, I + J)] if isinstance(I, list) else A[np.ix_(list(I) + list(J), list(I) + list(J))]
            ncomp, _ = connected_components(sub, directed=False)
            iso = int((sub.sum(1) == 0).sum())
            k = int((np.linalg.svd(bases[x].conj().T @ bases[y], compute_uv=False) > 1 - 1e-9).sum())
            out.append("(%d,%d): comps %d <= k %d, isolated %d" % (x, y, ncomp, k, iso))
    print(R.name, "|", "; ".join(out))
    # degree-one neighbourhoods
    G = gram(R); s = np.sqrt(R.c); worst = None; cnt = 0
    for a in range(R.n):
        for y in range(3):
            if R.ctx[a] == y: continue
            nb = [b for b in R.I[y] if A[a, b]]
            if len(nb) == 1:
                b = nb[0]; cnt += 1
                e1 = abs(abs(G[a, b]) - s[a] / s[b])
                bound = R.c[b] * (1 - 9 * R.c[b]) / (1 - 3 * R.c[b]) ** 2
                sl = bound - R.c[a]
                worst = sl if worst is None else min(worst, sl)
                if e1 > 1e-9 or sl < -1e-12: print("   VIOLATION", a, b, e1, sl)
    print("   degree-one neighbourhoods:", cnt, " min slack of c_a <= c_b(1-9c_b)/(1-3c_b)^2:", worst)
