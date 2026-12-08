"""Proposition 97 (one-dimensional pair sectors) checked on an extremal realization that has one.

The first edge blow-up of H33 (Proposition 88: a point and a C-line through it) has contexts (10, 12, 13), d = 21,
sectors (x, y, z) = (0, 1, 3).  Its A-C pair has a one-dimensional sector q.  Checks:
  (d) W^2 + W/2 = (I + K)/2 and G_XZ + 2 G_XY G_YZ = K_XZ, with K = 3 s s^T + R  (all six ordered triples);
  (a) m_C(a) = 1/3 - |alpha_a|^2 (1 - nu_a) / (9 c_a) <= 1/3, nu_a >= |alpha_a|^2 / (3 c_a + |alpha_a|^2), and A <-> C;
  (b) e = sum_{a~c} c_a c_c in [1/4, 1/3] and sum_{a~c} |alpha_a|^2 |gamma_c|^2 = 9 e - 2.
usage: python3 search/extremal_pair.py      (log: search/extremal_pair.log)
"""
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from affine_ghz import gram
def realize(Gm):
    w, V = np.linalg.eigh(Gm); k = w > 1e-9; return (V[:, k] * np.sqrt(w[k])).T
G, H, nP, nL = gram(3, 4); n = len(G); vecs = realize(G)
ctx = [list(range(nP)), list(range(nP, nP + nL)), list(range(nP + nL, n))]
Gm = vecs.T @ vecs
u, v = 0, next(j for j in ctx[2] if abs(Gm[0, j]) > 1e-9)
D, m = vecs.shape
vecs = np.vstack([vecs, np.zeros((1, m))]); e = np.zeros(D + 1); e[-1] = 1
gu, gv = vecs[:, u].copy(), vecs[:, v].copy()
vecs[:, u], vecs[:, v] = 0.6 * gu + 0.8 * e, 0.8 * gv + 0.6 * e
vecs = np.hstack([vecs, (-0.8 * gu + 0.6 * e)[:, None], (-0.6 * gv + 0.8 * e)[:, None]])
ctx[0].append(m); ctx[2].append(m + 1)
G = vecs.T @ vecs; N = len(G); W = G - np.eye(N); E = np.abs(W) > 1e-9
F = vecs @ vecs.T; w, Vf = np.linalg.eigh(F); psi = Vf[:, -1]
psi *= np.sign(psi @ vecs.sum(1)); s = vecs.T @ psi
Q = Vf[:, np.abs(w - 2) < 1e-6]; R = (vecs.T @ Q) @ (Q.T @ vecs); K = 3 * np.outer(s, s) + R
print("contexts", [len(I) for I in ctx], "| (d) W^2 + W/2 - (K+I)/2:", np.abs(W @ W + W / 2 - (K + np.eye(N)) / 2).max())
blk = lambda M, X, Y: M[np.ix_(ctx[X], ctx[Y])]
for X, Y, Z in [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]:
    print(f"  G_{X}{Z} + 2 G_{X}{Y} G_{Y}{Z} - K_{X}{Z}: {np.abs(blk(G, X, Z) + 2 * blk(G, X, Y) @ blk(G, Y, Z) - blk(K, X, Z)).max():.1e}")
# pair A-C has a 1-dim sector q: find it in S_A cap S_C orthogonal to psi
PA = vecs[:, ctx[0]] @ vecs[:, ctx[0]].T; PC = vecs[:, ctx[2]] @ vecs[:, ctx[2]].T
ww, VV = np.linalg.eigh(PA @ PC @ PA); I2 = VV[:, ww > 1 - 1e-8]; print("  dim S_A cap S_C =", I2.shape[1])
q = I2 - np.outer(psi, psi @ I2); q = np.linalg.svd(q)[0][:, 0]
al = vecs[:, ctx[0]].T @ q; ga = vecs[:, ctx[2]].T @ q; cA, cC = s[ctx[0]] ** 2, s[ctx[2]] ** 2
EA = E[np.ix_(ctx[0], ctx[2])]
e11 = cA @ EA @ cC; e22 = np.abs(al) ** 2 @ EA @ np.abs(ga) ** 2
print(f"  (b) pair A-C: e11 = {e11:.6f} (window [1/4, 1/3]), e22 = {e22:.6f}, 9 e11 - 2 = {9 * e11 - 2:.6f}")
mC = EA @ cC; nu = EA @ np.abs(ga) ** 2
print("  (a) m_C(a) max", mC.max(), "| formula err", np.abs(mC - (1 / 3 - np.abs(al) ** 2 * (1 - nu) / (9 * cA))).max(),
      "| nu >= |z|^2/(3+|z|^2):", np.all(nu >= (np.abs(al) ** 2 / cA) / (3 + np.abs(al) ** 2 / cA) - 1e-12))
mA = EA.T @ cA; nu2 = EA.T @ np.abs(al) ** 2
print("  (a) m_A(c) max", mA.max(), "| formula err", np.abs(mA - (1 / 3 - np.abs(ga) ** 2 * (1 - nu2) / (9 * cC))).max())
