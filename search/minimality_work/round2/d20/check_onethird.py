# Lemma P (1/3-pairs) and Corollary: in the equality case k = |X| - 8 of Theorem 3.53, (X, Z) is a 1/3-pair:
# f_Z(x) = 1/3 for x in X, f_X(z) = 1/3 for z in Z; then sum_z c_z |N_X(z)| = |X|/3, sum_x c_x |N_Z(x)| = |Z|/3.
import sys, os, itertools
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, "/home/user/threecontext/search")
import numpy as np
import pair_intersection as pi
reals = [pi.h33(), pi.blowup("point-C"), pi.blowup("point-B"), pi.blowup("B-C"),
         pi.certified("10_11_29"), pi.certified("11_11_16"), pi.certified("11_11_14")]
for R in reals:
    sizes = [len(I) for I in R.I]
    G = R.V.conj().T @ R.V
    adj = np.abs(G) > 1e-8
    print(R.name, sizes)
    for X, Y in itertools.permutations(range(3), 2):
        if sizes[X] > sizes[Y] or (sizes[X] == sizes[Y] and X > Y): continue
        Z = 3 - X - Y
        # k = dim(S_X cap S_Y)
        w = np.linalg.eigvalsh(R.Pi[X] @ R.Pi[Y] @ R.Pi[X]); k = int((w > 1 - 1e-8).sum())
        eq = (k == sizes[X] - 8)
        IX, IZ = R.I[X], R.I[Z]
        fZ = np.array([R.c[IZ][adj[x, IZ]].sum() for x in IX]); fX = np.array([R.c[IX][adj[z, IX]].sum() for z in IZ])
        degX = np.array([adj[z, IX].sum() for z in IZ]); degZ = np.array([adj[x, IZ].sum() for x in IX])
        line = "  pair (|X|,|Y|)=(%d,%d) k=%d %s | max|f_Z(x)-1/3|=%.1e max|f_X(z)-1/3|=%.1e" % (
            sizes[X], sizes[Y], k, "EQUALITY" if eq else "        ", np.abs(fZ - 1/3).max(), np.abs(fX - 1/3).max())
        if eq:
            line += " | sum c_z|N_X(z)| = %.6f (|X|/3 = %.6f), sum c_x|N_Z(x)| = %.6f (|Z|/3 = %.6f)" % (
                R.c[IZ] @ degX, sizes[X]/3, R.c[IX] @ degZ, sizes[Z]/3)
            rigX = int((np.abs(R.c[IX] - 1/9) < 1e-9).sum()); rigZ = int((np.abs(R.c[IZ] - 1/9) < 1e-9).sum())
            line += " | rigid in X: %d, rigid in Z: %d, min deg_X(z) = %d, min deg_Z(x) = %d" % (rigX, rigZ, degX.min(), degZ.min())
        print(line)
