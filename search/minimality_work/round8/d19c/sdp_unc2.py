"""d19c: extended local Gram SDP (11 vectors) for a Y-uncovered pair x != x' of one context.
Vectors 0 psi, 1 x^, 2 x'^, 3 Pi_Y x^, 4 Pi_Z x^, 5 Pi_Y x'^, 6 Pi_Z x'^, 7 Pi_Z Pi_Y x^, 8 Pi_Y Pi_Z x^,
9 Pi_Z Pi_Y x'^, 10 Pi_Y Pi_Z x'^.  Relations: those of sdp_unc.py plus the consequences of idempotence/Hermiticity of
Pi_Y, Pi_Z, Pi_V psi = psi and triangle-freeness for the new vectors (listed below). Question: does max c + c' under
G35 = 0 drop below 0.216 (guidance for next idea 3)?"""
import os
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np, cvxpy as cp
from sdp_unc import CON as CON7
def eq(a, b):  # G[a] - G[b] = 0 for index pairs a, b
    d = {}
    d[tuple(sorted(a))] = d.get(tuple(sorted(a)), 0) + 1
    d[tuple(sorted(b))] = d.get(tuple(sorted(b)), 0) - 1
    return {k: v for k, v in d.items() if v != 0}
NEW = [
 # v7 = Pi_Z v3
 eq((0,7),(0,3)), eq((7,7),(3,7)), eq((1,7),(3,4)), eq((4,7),(3,4)), eq((6,7),(3,6)), eq((2,7),(3,6)), eq((5,7),(3,9)),
 # v8 = Pi_Y v4
 eq((0,8),(0,4)), eq((8,8),(4,8)), eq((1,8),(3,4)), eq((3,8),(3,4)), eq((5,8),(4,5)), eq((2,8),(4,5)), eq((6,8),(4,10)),
 # v9 = Pi_Z v5
 eq((0,9),(0,5)), eq((9,9),(5,9)), eq((2,9),(5,6)), eq((6,9),(5,6)), eq((4,9),(4,5)), eq((1,9),(4,5)),
 # v10 = Pi_Y v6
 eq((0,10),(0,6)), eq((10,10),(6,10)), eq((2,10),(5,6)), eq((5,10),(5,6)), eq((3,10),(3,6)), eq((1,10),(3,6)),
 # Pi_Z v7 = v7, Pi_Y v8 = v8 etc.: <v4|v9> = <Pi_Z x^|Pi_Z v5> = <Pi_Z x^|v5> (already), <v7|v9> = <Pi_Y x^|Pi_Z Pi_Y x'^>
 eq((7,9),(3,9)), eq((8,10),(4,10)), eq((7,4),(3,4)),
 # <v7|v6> handled; <v8|v3>: done; <v7|v8> = <Pi_Z Pi_Y x^|Pi_Y Pi_Z x^> = <Pi_Y x^|Pi_Z Pi_Y Pi_Z x^>: no simplification
]
def solve(hyps, n=11, extra_rel=True):
    G = cp.Variable((n, n), symmetric=True)
    cons = [G >> 0, G[0, 0] == 1]
    rels = CON7 + (NEW if extra_rel else []) + hyps
    for A in rels:
        cons.append(sum(v*G[i, j] for (i, j), v in A.items()) == 0)
    pr = cp.Problem(cp.Maximize(G[1, 1] + G[2, 2]), cons); pr.solve(solver=cp.CLARABEL)
    return pr.value, G.value
v, G = solve([], n=7, extra_rel=False); print("7 vectors, no hypothesis: %.6f (2/9)" % v)
v, G = solve([], n=11); print("11 vectors, no hypothesis: %.6f" % v)
v, G = solve([{(3,5):1}], n=7, extra_rel=False); print("7 vectors, Y-uncovered: %.6f" % v)
v, G = solve([{(3,5):1}], n=11); print("11 vectors, Y-uncovered: %.6f -> u + u' > %.5f" % (v, 2 - 9*v))
