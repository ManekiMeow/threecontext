# Generic complex edge blow-ups of H33 (Prop. 1.10) as extra S18 test instances; re-run the referee's identity checks.
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"
sys.path.insert(0, '/home/user/threecontext/search'); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from pair_intersection import h33_gram, vecs, Real
import importlib.util
spec = importlib.util.spec_from_file_location("indep", os.path.join(os.path.dirname(os.path.abspath(__file__)), "indep_s18.py"))
src = open(spec.origin).read().split("for nm, (a, y, z) in")[0]
ns = {}; exec(src, ns); analyse = ns['analyse']
rng = np.random.default_rng(5)
def generic(which, rng):
    G, ctx = h33_gram(); V = vecs(G).astype(complex); ctx = list(ctx); Gm = V.conj().T @ V
    I1 = [i for i in range(33) if ctx[i] == 1]; I2 = [i for i in range(33) if ctx[i] == 2]
    if which == "point-C": u, v = 0, next(j for j in I2 if abs(Gm[0, j]) > 1e-9)
    else: u, v = 0, next(j for j in I1 if abs(Gm[0, j]) > 1e-9)
    D = V.shape[0]; V = np.vstack([V, np.zeros((1, 33))]); e = np.zeros(D + 1, complex); e[-1] = 1
    def unit2():
        z = rng.normal(size=2) + 1j * rng.normal(size=2); return z / np.linalg.norm(z)
    (a, b), (c, d) = unit2(), unit2()
    gu, gv = V[:, u].copy(), V[:, v].copy()
    V[:, u], V[:, v] = a * gu + b * e, c * gv + d * e
    V = np.hstack([V, (-np.conj(b) * gu + np.conj(a) * e)[:, None], (-np.conj(d) * gv + np.conj(c) * e)[:, None]]); ctx += [ctx[u], ctx[v]]
    R = Real(V, ctx, "generic blow-up %s |a|^2=%.3f |c|^2=%.3f" % (which, abs(a) ** 2, abs(c) ** 2))
    ov = R.V.conj().T @ R.psi; R.V = R.V * (ov / np.abs(ov))[None, :]  # correct rephasing for complex vectors
    # sanity: GHZ realization? contexts orthonormal, non-edges orthogonal is automatic, triangle-free check
    Gr = np.abs(R.V.conj().T @ R.V) > 1e-9; n = R.n
    for k in range(3):
        I = R.I[k]; assert np.abs(R.V[:, I].conj().T @ R.V[:, I] - np.eye(len(I))).max() < 1e-12
        assert np.linalg.norm(R.V[:, I] @ (R.V[:, I].conj().T @ R.psi) - R.psi) < 1e-10
    A0, A1, A2 = R.I
    tri = sum(1 for x in A0 for y in A1 if Gr[x, y] for z in A2 if Gr[x, z] and Gr[y, z])
    print(R.name, "triangles:", tri, "c-sum per ctx:", [round(R.c[I].sum(), 12) for I in R.I])
    return R
for k in range(3):
    R = generic("point-C", rng); analyse(R, 0, 1, 2, R.name)
    R = generic("point-B", rng); analyse(R, 0, 2, 1, R.name)
