"""d19c: local Gram SDP for a pair x != x' of one context X without a common Y-neighbour ("Y-uncovered").
Vectors 0 psi, 1 x^, 2 x'^, 3 Pi_Y x^, 4 Pi_Z x^, 5 Pi_Y x'^, 6 Pi_Z x'^ (x^ = s_x g_x); G = Re Gram, G00 = 1.
Relations as in round6/d19/cert_path.py (CON[:-1]); hypothesis G35 = <Pi_Y x^|Pi_Y x'^> = 0.
Prints max (c + c'), and the max of c + c' under extra caps, to see the threshold u + u' = 2 - 9(c + c')."""
import os
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np, cvxpy as cp

CON = [
 {(0,1):1,(1,1):-1}, {(0,2):1,(2,2):-1}, {(1,2):1},
 {(0,3):1,(1,1):-1}, {(0,4):1,(1,1):-1}, {(0,5):1,(2,2):-1}, {(0,6):1,(2,2):-1},
 {(1,3):1,(3,3):-1}, {(1,4):1,(4,4):-1}, {(2,5):1,(5,5):-1}, {(2,6):1,(6,6):-1},
 {(1,5):1,(2,3):-1}, {(3,5):1,(2,3):-1}, {(1,6):1,(2,4):-1}, {(4,6):1,(2,4):-1},
 {(3,4):1}, {(5,6):1}]

def solve(hyps, extra=None, obj="sum"):
    G = cp.Variable((7, 7), symmetric=True)
    cons = [G >> 0, G[0, 0] == 1]
    for A in CON + hyps:
        cons.append(sum(v*G[i, j] for (i, j), v in A.items()) == 0)
    if extra: cons += extra(G)
    o = G[1, 1] + G[2, 2] if obj == "sum" else obj(G)
    pr = cp.Problem(cp.Maximize(o), cons); pr.solve(solver=cp.CLARABEL)
    return pr.value, G.value

v, G = solve([])
print("no hypothesis: max c + c' = %.6f (2/9 = %.6f)" % (v, 2/9))
v, G = solve([{(3,6):1}])
print("R6-ORD sanity (G36 = 0): max c + c' = %.6f (8/45 = %.6f)" % (v, 8/45))
v, G = solve([{(3,5):1}])
print("Y-uncovered (G35 = 0): max c + c' = %.6f  ->  u + u' > %.5f" % (v, 2 - 9*v))
print("   optimum c, c' = %.6f %.6f" % (G[1,1], G[2,2]))
v, G = solve([{(3,5):1}, {(4,6):1}])
print("doubly uncovered (G35 = G46 = 0): max c + c' = %.6f (1/5 = 0.2 from (U1))" % v)
# threshold profile: max c' given c (so u' > ...) for the uncovered pair
for c in [1/9, 0.110, 0.108, 0.105, 0.1, 0.09]:
    v, G = solve([{(3,5):1}], extra=lambda G, c=c: [G[1, 1] == c], obj=lambda G: G[2, 2])
    print("   c = %.4f (u = %.4f): max c' = %.6f (u' >= %.5f), u + u' >= %.5f" % (c, 1 - 9*c, v, 1 - 9*v, 2 - 9*c - 9*v))
