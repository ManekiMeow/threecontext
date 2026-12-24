# Lemma P (exact pairs): if Pi_Z E Pi_X = 0 then (X,Z) is a 1/3-pair and sum_z c_z |N_X(z)| = |X|/3.
import sys, os, itertools
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, "/home/user/threecontext/search")
import numpy as np
import pair_intersection as pi
reals = [pi.h33(), pi.blowup("point-C"), pi.blowup("point-B"), pi.blowup("B-C"),
         pi.certified("10_11_29"), pi.certified("11_11_16"), pi.certified("11_11_14")]
for R in reals:
    sizes = [len(I) for I in R.I]
    G = R.V.conj().T @ R.V; adj = np.abs(G) > 1e-8
    print(R.name, sizes)
    for X, Z in itertools.combinations(range(3), 2):
        nrm = np.linalg.norm(R.Pi[Z] @ R.E @ R.Pi[X], 2)
        IX, IZ = R.I[X], R.I[Z]
        fZ = np.array([R.c[IZ][adj[x, IZ]].sum() for x in IX]); fX = np.array([R.c[IX][adj[z, IX]].sum() for z in IZ])
        degX = np.array([adj[z, IX].sum() for z in IZ])
        s = "  (|X|,|Z|)=(%d,%d) ||Pi_Z E Pi_X|| = %.2e" % (sizes[X], sizes[Z], nrm)
        if nrm < 1e-9:
            rigX = int((np.abs(R.c[IX] - 1/9) < 1e-9).sum()); rigZ = int((np.abs(R.c[IZ] - 1/9) < 1e-9).sum())
            s += "  EXACT: max|f-1/3| = %.1e, sum c_z|N_X(z)| - |X|/3 = %.1e, rigid X/Z = %d/%d" % (
                max(np.abs(fZ - 1/3).max(), np.abs(fX - 1/3).max()), R.c[IZ] @ degX - sizes[X]/3, rigX, rigZ)
        print(s)
