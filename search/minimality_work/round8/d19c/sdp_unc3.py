"""d19c: local SDP for a Y-uncovered pair with the neighbourhood vectors p = P_{N_Y(x)} psi, p' = P_{N_Y(x')} psi
(N_Y(x), N_Y(x') disjoint).  Vectors 0..6 as in sdp_unc.py, 7 p, 8 p'.  New relations: |p|^2 = <psi|p>,
<p|Pi_Y x^> = <p|x^> = <psi|Pi_Y x^>, <p|Pi_Y x'^> = <p|x'^> = 0, <p|p'> = 0, <p|Pi_Z x^> = 0 (triangle-free), and the
same with x <-> x'.  Guidance only (does max c + c' drop below 0.216?)."""
import os
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np, cvxpy as cp
import contextlib, io
with contextlib.redirect_stdout(io.StringIO()):
    from sdp_unc import CON as CON7
NEW = [{(7,7):1,(0,7):-1}, {(3,7):1,(0,3):-1}, {(1,7):1,(0,3):-1}, {(5,7):1}, {(2,7):1}, {(7,8):1}, {(4,7):1},
       {(8,8):1,(0,8):-1}, {(5,8):1,(0,5):-1}, {(2,8):1,(0,5):-1}, {(3,8):1}, {(1,8):1}, {(6,8):1},
       {(3,5):1}]
G = cp.Variable((9, 9), symmetric=True)
cons = [G >> 0, G[0, 0] == 1] + [sum(v*G[i, j] for (i, j), v in A.items()) == 0 for A in CON7 + NEW]
pr = cp.Problem(cp.Maximize(G[1, 1] + G[2, 2]), cons); pr.solve(solver=cp.CLARABEL)
print("9 vectors (with neighbourhood vectors p, p'), Y-uncovered: max c + c' = %.6f -> u + u' > %.5f" % (pr.value, 2 - 9*pr.value))
print("   at optimum: c = %.5f, c' = %.5f, f_Y(x) = |p|^2 = %.5f, f_Y(x') = %.5f" % (G.value[1,1], G.value[2,2], G.value[7,7], G.value[8,8]))
