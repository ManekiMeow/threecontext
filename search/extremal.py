"""Extremal realizations (n = 2d - 7): checks for Proposition 83 and Theorem 84 (exclusions/02-projection-bound.md).

(a) The four-eigenvalue polynomial: W^4 - (5/2)W^3 + (5/2)W - I = 0 with tr W = tr W^3 = 0 and a simple eigenvalue 2
    forces the multiplicities 2^1, 1^q, (1/2)^16, (-1)^(10+q), i.e. n = 27 + 2q and d = 17 + q (exact, sympy).
(b) H33 has exactly this spectrum with q = 3 (exact: p(W) = 0 in Q(sqrt 3)).
(c) Degenerate extremal realizations exist in every dimension d >= 20: split a point p of H33 into
    p' = a g_p + b e, p'' = -b g_p + a e (e a new unit vector) and add e to a line context.  n grows by 2, d by 1,
    the graph stays triangle-free and theta = 3, but e has probability 0.  Checked numerically for d = 21, 22, 23.
(d) Edge blow-ups (Proposition 88): for an edge u ~ v, replace g_u by a g_u + b e, -b g_u + a e and g_v by
    c g_v + d e, -d g_v + c e.  All probabilities stay positive.  Checked for d = 21, 22, 23; the first blow-up
    (a point and a C-line through it) has contexts (10, 12, 13), the shape forced by Theorem 84.
(e) Lemma 92 (the trine cocycle) on H33.

usage: python3 search/extremal.py      (seconds)
"""
import os
import sys

import networkx as nx
import numpy as np
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from affine_ghz import gram  # noqa: E402

# (a)
p, q, r, t = sp.symbols("p q r t", nonnegative=True, integer=True)
sol = sp.solve([2 * p + q + r / 2 - t, 8 * p + q + r / 8 - t], [r, t], dict=True)[0]
n_expr = sp.expand(p + q + sol[r] + sol[t])
print(f"(a) tr W = tr W^3 = 0:  r = {sol[r]}, t = {sol[t]}, n = {n_expr};  p = 1: n = {n_expr.subs(p, 1)}, "
      f"d = n - t = {sp.expand(n_expr - sol[t]).subs(p, 1)}")

# (b)
G, H, nP, nL = gram(3, 4)
n = len(G)
Ws = sp.zeros(n, n)
for i in range(n):
    for j in range(n):
        if i != j and abs(G[i, j]) > 1e-9:
            Ws[i, j] = sp.Rational(1, 2) if abs(G[i, j] - 0.5) < 1e-9 else 1 / sp.sqrt(12)
P = Ws ** 4 - sp.Rational(5, 2) * Ws ** 3 + sp.Rational(5, 2) * Ws - sp.eye(n)
print("(b) H33: p(W) = 0 exactly:", all(sp.nsimplify(sp.expand(x)) == 0 for x in P),
      "| tr W, tr W^3:", sp.simplify(Ws.trace()), sp.simplify((Ws ** 3).trace()))


# (c)
def realize(Gm):
    w, V = np.linalg.eigh(Gm)
    keep = w > 1e-9
    return (V[:, keep] * np.sqrt(w[keep])).T          # columns are event vectors


def check(vecs, ctx, tag):
    Gm = vecs.T @ vecs
    m = len(Gm)
    for I in ctx:
        assert np.allclose(Gm[np.ix_(I, I)], np.eye(len(I)), atol=1e-9)
    Hh = nx.Graph()
    Hh.add_nodes_from(range(m))
    Hh.add_edges_from((i, j) for i in range(m) for j in range(i + 1, m) if abs(Gm[i, j]) > 1e-9)
    tri = sum(nx.triangles(Hh).values()) // 3
    w, V = np.linalg.eigh(Gm)
    d = int(np.sum(w > 1e-9))
    v = V[:, -1]
    c = 3 * v ** 2
    ev = np.round(np.linalg.eigvalsh(Gm - np.eye(m)), 6)
    spec = {float(x): int(np.sum(ev == x)) for x in sorted(set(ev))}
    print(f"    {tag}: n = {m}, d = {d}, 2d - 7 = {2 * d - 7}, triangles = {tri}, top eigenvalue of G = {w[-1]:.6f}, "
          f"context masses = {[round(float(c[I].sum()), 6) for I in ctx]}, min probability = {c.min():.1e}, "
          f"spectrum of W = {spec}")


vecs = realize(G)
ctx = [list(range(nP)), list(range(nP, nP + nL)), list(range(nP + nL, n))]
print("(c) padding H33 (a = 0.6, b = 0.8)")
check(vecs, ctx, "H33")
for k in range(3):
    D, m = vecs.shape
    vecs = np.vstack([vecs, np.zeros((1, m))])
    e = np.zeros(D + 1)
    e[-1] = 1
    gp = vecs[:, ctx[0][k]].copy()
    vecs[:, ctx[0][k]] = 0.6 * gp + 0.8 * e
    vecs = np.hstack([vecs, (-0.8 * gp + 0.6 * e)[:, None], e[:, None]])
    ctx[0].append(m)
    ctx[1].append(m + 1)
    check(vecs, ctx, f"padded x{k + 1}")


print("(d) edge blow-ups of H33 (all probabilities positive)")
vecs = realize(G)
ctx = [list(range(nP)), list(range(nP, nP + nL)), list(range(nP + nL, n))]
Gm = vecs.T @ vecs
todo = [(0, next(j for j in ctx[2] if abs(Gm[0, j]) > 1e-9)),          # point 0 and a C-line through it
        (1, next(j for j in ctx[1] if abs(Gm[1, j]) > 1e-9)),          # point 1 and a B-line through it
        (ctx[1][0], next(j for j in ctx[2] if abs(Gm[ctx[1][0], j]) > 1e-9))]   # a B-C edge
for k, (u, v) in enumerate(todo):
    D, m = vecs.shape
    vecs = np.vstack([vecs, np.zeros((1, m))])
    e = np.zeros(D + 1)
    e[-1] = 1
    gu, gv = vecs[:, u].copy(), vecs[:, v].copy()
    vecs[:, u], vecs[:, v] = 0.6 * gu + 0.8 * e, 0.8 * gv + 0.6 * e
    vecs = np.hstack([vecs, (-0.8 * gu + 0.6 * e)[:, None], (-0.6 * gv + 0.8 * e)[:, None]])
    for w, new in ((u, m), (v, m + 1)):
        next(I for I in ctx if w in I).append(new)
    check(vecs, ctx, f"blow-up x{k + 1} (contexts {[len(I) for I in ctx]})")

print("(e) Lemma 92 on H33: M_XY = 2(ss^T + R) o (J - E) - 4 ss^T o E satisfies M_AB M_BC = M_AC, M_XY M_XY^T = I - P_X")
G, H, nP, nL = gram(3, 4)
n = len(G)
vecs = realize(G)
F = vecs @ vecs.T                                   # frame operator in the 20-dim span
w, Vf = np.linalg.eigh(F)
Q = Vf[:, np.abs(w - 2) < 1e-6]
R = (vecs.T @ Q) @ (Q.T @ vecs)
s = np.sqrt(np.abs(vecs.T @ Vf[:, np.argmax(w)]) ** 2)
E = (np.abs(G) > 1e-9) & ~np.eye(n, dtype=bool)
ctx = [list(range(nP)), list(range(nP, nP + nL)), list(range(nP + nL, n))]
S = np.outer(s, s)
Mf = 2 * (S + R) * (~E) - 4 * S * E
blk = lambda X, Y: Mf[np.ix_(ctx[X], ctx[Y])]
errs = [np.abs(blk(0, 1) @ blk(1, 2) - blk(0, 2)).max(), np.abs(blk(1, 0) @ blk(0, 2) - blk(1, 2)).max()]
for X in range(3):
    Y = (X + 1) % 3
    I = ctx[X]
    PX = np.outer(s[I], s[I]) + R[np.ix_(I, I)]
    errs.append(np.abs(blk(X, Y) @ blk(X, Y).T - (np.eye(len(I)) - PX)).max())
print(f"    max errors {['%.1e' % e for e in errs]}")
