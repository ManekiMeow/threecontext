"""Check of GP8 (Gram-phase lemma without (T3)) on rank-one 10-contexts of the test realizations:
on D_X-edges conj(r_a) r_a' = -3/(4 nu_X - 1); D_X connected => nu_X = 1.  Prints components of D_X."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
def comps(n, edges):
    par = list(range(n))
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for a, b in edges: par[f(a)] = f(b)
    cs = {}
    for i in range(n): cs.setdefault(f(i), []).append(i)
    return sorted(cs.values(), key=len)
for R in base_realizations() + extra_realizations() + split_realizations():
    R = fix_phases(R); G = R.V.conj().T @ R.V; adj = np.abs(G) > 1e-9
    for k in range(3):
        A = R.I[k]
        if len(A) != 10 or R.c[A].min() < 1e-12: continue
        E = R.E; Om = 4 * E @ R.Pi[k] @ E
        if int((np.linalg.eigvalsh((Om + Om.conj().T) / 2) > 1e-9).sum()) != 1: continue
        w, V = np.linalg.eigh(R.Pi[k] @ E @ E @ R.Pi[k]); l = V[:, -1]
        lam = l.conj() @ R.V[:, A]; s = np.sqrt(R.c[A]); r = lam / s
        for X in [j for j in range(3) if j != k]:
            XI = R.I[X]; nu = np.linalg.norm(R.Pi[X] @ l) ** 2
            N = [set(XI[adj[a, XI]]) for a in A]
            edges = [(i, j) for i in range(10) for j in range(i + 1, 10) if not (N[i] & N[j])]
            err = max([abs(np.conj(r[i]) * r[j] + 3 / (4 * nu - 1)) for (i, j) in edges], default=0.0) if abs(4*nu-1) > 1e-9 else None
            cs = comps(10, edges)
            print("%-42s ctx%d X=ctx%d |X|=%d nu=%.3f  #D_X-edges=%2d  components %s  Gram-edge err %s" % (
                R.name[:42], k, X, len(XI), nu, len(edges), [len(c) for c in cs], "%.1e" % err if err is not None else "-"))
