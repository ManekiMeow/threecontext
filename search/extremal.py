"""Extremal realizations (n = 2d - 7): checks for Proposition 83 and Theorem 84 (exclusions/02-projection-bound.md).

(a) The four-eigenvalue polynomial: W^4 - (5/2)W^3 + (5/2)W - I = 0 with tr W = tr W^3 = 0 and a simple eigenvalue 2
    forces the multiplicities 2^1, 1^q, (1/2)^16, (-1)^(10+q), i.e. n = 27 + 2q and d = 17 + q (exact, sympy).
(b) H33 has exactly this spectrum with q = 3 (exact: p(W) = 0 in Q(sqrt 3)).
(c) Degenerate extremal realizations exist in every dimension d >= 20: split a point p of H33 into
    p' = a g_p + b e, p'' = -b g_p + a e (e a new unit vector) and add e to a line context.  n grows by 2, d by 1,
    the graph stays triangle-free and theta = 3, but e has probability 0.  Checked numerically for d = 21, 22, 23.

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
