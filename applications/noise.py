"""Exact noncontextuality thresholds for H33 (see README.md in this directory).

Noncontextual behaviours form the stable-set polytope of the exclusivity graph.  H is triangle-free, so the stable
sets are the empty set, the single events and the edges of H, and membership is a small linear program.

Run from the repository root:  python3 applications/noise.py
"""
import os, sys, numpy as np
from scipy.optimize import linprog
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from H33.h33 import graph

labels, adj, G = graph(); n = len(adj)
edges = [(i, j) for i in range(n) for j in range(i + 1, n) if adj[i, j]]
cols = [np.eye(n)[i] for i in range(n)] + [np.eye(n)[i] + np.eye(n)[j] for i, j in edges]
M = np.array(cols).T                                    # n x (n + |E|): the nonzero stable sets
p_ideal = np.r_[np.full(9, 1 / 9), np.full(24, 1 / 12)]


def largest_t(p0, p1):
    """Largest t in [0,1] with p0 + t (p1 - p0) noncontextual (p0 is assumed noncontextual)."""
    k = M.shape[1]                                      # variables: weights (k), t
    c = np.r_[np.zeros(k), -1.0]
    A_eq = np.c_[M, -(p1 - p0)]; b_eq = p0
    A_ub = np.r_[np.ones(k), 0.0][None]; b_ub = [1.0]
    r = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(0, None)] * k + [(0, 1)])
    return r.x[-1]

print("white noise on the state: critical visibility", largest_t(np.full(n, 1 / 20), p_ideal), " (7/27 =", 7 / 27, ")")
print("losses (no event recorded): critical efficiency", largest_t(np.zeros(n), p_ideal), " (2/3)")
