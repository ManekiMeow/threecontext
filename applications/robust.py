"""Certified bits against white noise for the three rigid graphs H33, H(4,3) and Perkel (see README.md).

The behaviour is p = v p_ideal + (1 - v)/d, with d the dimension of the realization, and the adversary is
constrained by the full behaviour.  Run from the repository root:  python3 applications/robust.py
"""
import os, sys, numpy as np, networkx as nx
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "search")); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from affine_ghz import gram, net
from perkel import perkel
from thetabody import guess_sym

VS = [1, 0.999, 0.99, 0.98, 0.95, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4]
out = {}

# H(4,3): 16 points, two copies of 12 lines, dimension 27.  The 16 translations preserve the contexts, are
# transitive on the points, and have the parallel classes as orbits on each copy of the lines.
G, H, nP, nL = gram(4, 3); adj = nx.to_numpy_array(H, dtype=int)
_, lines = net(4, 3); classes = sorted({m for m, _ in lines}, key=str)
orbits = [list(range(nP))] + [[off + j for j, (m, _) in enumerate(lines) if m == c]
                               for off in (nP, nP + nL) for c in classes]
p_ideal = np.r_[np.full(nP, 1 / 16), np.full(2 * nL, 1 / 12)]
out["H(4,3) points"] = [guess_sym(adj, orbits, orbits[0], p_obs=v * p_ideal + (1 - v) / 27) for v in VS]
print("H(4,3) done", flush=True)

# Perkel: 3 x 19 events, dimension 37.  The translations x -> x + 1 preserve the contexts and are transitive on each.
P = perkel(); nodes = list(P.nodes()); adj = nx.to_numpy_array(P, nodelist=nodes, dtype=int)
orbits = [[i for i, (a, x) in enumerate(nodes) if a == k] for k in range(3)]
out["Perkel"] = [guess_sym(adj, orbits, orbits[0], p_obs=np.full(57, v / 19 + (1 - v) / 37)) for v in VS]

print("\n    v     " + "   ".join(f"{k:>14s}" for k in out))
for t, v in enumerate(VS):
    print(f"  {v:6.3f}  " + "   ".join(f"{-np.log2(out[k][t]):14.3f}" for k in out))
