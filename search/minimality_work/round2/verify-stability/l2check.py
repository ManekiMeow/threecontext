import os, sys
os.environ["OMP_NUM_THREADS"] = "1"
sys.path.insert(0, '/home/user/threecontext/search')
import numpy as np
from pair_intersection import blowup, certified
for nm, (a, y, z) in [("point-C", (0, 1, 2)), ("point-B", (0, 2, 1))]:
    R = blowup(nm); V = R.V; G = np.abs(V.conj().T @ V) > 1e-9; c = R.c
    A, Y, Z = R.I[a], R.I[y], R.I[z]
    rig = set(x for x in A if abs(9 * c[x] - 1) < 1e-9); nonrig = set(A) - rig
    bad = []
    for yy in Y:
        N = [x for x in A if G[x, yy]]
        if len(N) == 3 and not set(N) <= rig: bad.append(("Y", yy, N))
    for zz in Z:
        N = [x for x in A if G[x, zz]]
        if len(N) == 4 and not nonrig <= set(N): bad.append(("Z", zz, N))
    print(nm, "non-rigid:", sorted(nonrig), "violations of L2 equality cases:", bad)
# GF beyond 10 events: tr Omega = |A| - 9 and the nbhd equation for 11-, 12-, 13-event contexts (sanity of derivation)
for R in [blowup("point-C"), certified("11_11_16"), certified("10_11_29")]:
    V = R.V; psi = R.psi; E = R.E; s = np.real(V.conj().T @ psi); G = V.conj().T @ V
    for k in range(3):
        A = R.I[k]; PA = V[:, A] @ V[:, A].conj().T
        Yv = np.vstack([3 * s[A][None, :], 2 * E @ V[:, A]])
        L = Yv @ Yv.conj().T; Om = 4 * E @ PA @ E
        e1 = np.abs(np.linalg.norm(Yv, axis=0) - 1).max(); e2 = abs(L[0, 0] - 9) + np.abs(L[0, 1:]).max() + np.abs(L[1:, 1:] - Om).max()
        e3 = 0
        for w in range(R.n):
            if R.ctx[w] == k: continue
            N = [i for i, x in enumerate(A) if abs(G[x, w]) > 1e-9]
            lhs = Yv[:, N] @ (Yv[:, N].conj().T @ np.concatenate([[s[w]], V[:, w]]))
            rhs = np.concatenate([[3 * s[w]], 2 * E @ PA @ V[:, w]]); e3 = max(e3, np.abs(lhs - rhs).max())
        print("  %s ctx %d (|A|=%d): |y|=1 err %.1e frame err %.1e nbhd err %.1e tr Om = %.6f (|A|-9 = %d)" % (R.name, k, len(A), e1, e2, e3, np.real(np.trace(Om)), len(A) - 9))
