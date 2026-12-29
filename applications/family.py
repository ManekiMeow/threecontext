"""Certified randomness in larger three-context GHZ graphs (see randomness.md).

For each graph: the range of each event's probability over all realizations that reach S = 3.  If the range of an
event is a point, its probability is the same in every realization, and the largest one in a context is the
guessing probability of that context.

Run from the repository root:  python3 applications/family.py
"""
import os, sys, numpy as np, networkx as nx
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "search")); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from affine_ghz import gram
from perkel import perkel
from thetabody import event_range

rows = []
for q, r in [(3, 4), (4, 3), (4, 4), (4, 5), (5, 3), (7, 3)]:
    G, H, nP, nL = gram(q, r); adj = nx.to_numpy_array(H, dtype=int)
    d = int(np.sum(np.linalg.eigvalsh(G) > 1e-9))
    pt = (event_range(adj, 0, 3, "min"), event_range(adj, 0, 3))
    ln = (event_range(adj, nP, 3, "min"), event_range(adj, nP, 3))
    rows.append((f"H({q},{r})", len(adj), (nP, nL, nL), d, pt, ln))
    print(rows[-1], flush=True)

P = perkel(); adj = nx.to_numpy_array(P, dtype=int)
ev = (event_range(adj, 0, 3, "min"), event_range(adj, 0, 3))
print(("Perkel", len(adj), (19, 19, 19), 37, ev), flush=True)

print("\ngraph      n   contexts        d    bits(points)  bits(lines)   log2(d)   noise tolerated")
for name, n, ctx, d, pt, ln in rows:
    tol = 1 / (3 - n / d)
    print(f"{name:8s} {n:4d}  {str(ctx):14s} {d:4d}    {-np.log2(pt[1]):6.3f}       {-np.log2(ln[1]):6.3f}      "
          f"{np.log2(d):6.3f}    {tol:6.3f}")
print(f"Perkel     57  (19, 19, 19)     37    {-np.log2(ev[1]):6.3f} (all events)          {np.log2(37):6.3f}    {1/(3-57/37):6.3f}")
