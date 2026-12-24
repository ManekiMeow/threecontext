"""Exact dual certificate for the ordered 3-path theorem (round6/d19, ORD).
Claim: if x != x' lie in one context X and Re<Pi_Y g_x|Pi_Z g_x'> <= 0 then c_x + c_x' <= 8/45.
Vectors 0 psi, 1 x^, 2 x'^, 3 Pi_Y x^, 4 Pi_Z x^, 5 Pi_Y x'^, 6 Pi_Z x'^ (x^ = s_x g_x), G = Re Gram matrix.
S = mu E00 - E11 - E22 - sum_k lam_k A_k (A_k = homogeneous constraints), <S, G> = mu - c - c'.  S > 0 exactly (LDL^T, fractions).
lam_18 multiplies the hypothesis entry G36; it must be <= 0 or >= 0 as needed for the one-sided version.
usage: python3 cert_path.py [find]   (find: recompute the multipliers with cvxpy and round them)"""
import os, sys, json
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
from fractions import Fraction as Fr
import numpy as np

# constraints as dict {(i,j): coeff} meaning sum coeff*G_ij = 0  (i<=j)
CON = [
 {(0,1):1,(1,1):-1}, {(0,2):1,(2,2):-1}, {(1,2):1},
 {(0,3):1,(1,1):-1}, {(0,4):1,(1,1):-1}, {(0,5):1,(2,2):-1}, {(0,6):1,(2,2):-1},
 {(1,3):1,(3,3):-1}, {(1,4):1,(4,4):-1}, {(2,5):1,(5,5):-1}, {(2,6):1,(6,6):-1},
 {(1,5):1,(2,3):-1}, {(3,5):1,(2,3):-1}, {(1,6):1,(2,4):-1}, {(4,6):1,(2,4):-1},
 {(3,4):1}, {(5,6):1},
 {(3,6):1}]                       # last: hypothesis
MU = Fr(8, 45)
# involution x <-> x', Y <-> Z : indices 1<->2, 3<->6, 4<->5
PERM = {0:0, 1:2, 2:1, 3:6, 6:3, 4:5, 5:4}

def build(lam, mu, zero=0):
    S = [[zero]*7 for _ in range(7)]
    S[0][0] += mu; S[1][1] -= 1; S[2][2] -= 1
    for l, A in zip(lam, CON):
        for (i, j), v in A.items():
            if i == j: S[i][i] -= l*v
            else: S[i][j] -= l*v/2; S[j][i] -= l*v/2
    return S

def ldl_positive(S):
    n = len(S); M = [row[:] for row in S]; piv = []
    for k in range(n):
        p = M[k][k]; piv.append(p)
        if p <= 0: return False, piv
        for i in range(k+1, n):
            f = M[i][k]/p
            for j in range(k, n): M[i][j] -= f*M[k][j]
    return True, piv

def find(den=2000):
    import cvxpy as cp
    lam = cp.Variable(len(CON)); t = cp.Variable()
    S = cp.Constant(np.diag([float(MU), -1., -1., 0, 0, 0, 0]))
    for k, A in enumerate(CON):
        M = np.zeros((7, 7))
        for (i, j), v in A.items():
            if i == j: M[i, i] += v
            else: M[i, j] += v/2; M[j, i] += v/2
        S = S - lam[k]*M
    pr = cp.Problem(cp.Maximize(t), [S - t*np.eye(7) >> 0, lam <= 50, lam >= -50]); pr.solve(solver=cp.CLARABEL)
    print("max min-eigenvalue of S at mu = 8/45:", pr.value)
    return [Fr(int(round(v*den)), den) for v in lam.value]

if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__)); fn = os.path.join(here, "cert_path.json")
    if len(sys.argv) > 1 and sys.argv[1] == "find":
        for den in (50, 100, 200, 500, 1000, 5000):
            lam = find(den); ok, piv = ldl_positive(build(lam, MU, Fr(0)))
            print("den", den, "ok", ok, "min pivot", float(min(piv)))
            if ok: break
        json.dump([str(l) for l in lam], open(fn, "w"))
    lam = [Fr(s) for s in json.load(open(fn))]
    ok, piv = ldl_positive(build(lam, MU, Fr(0)))
    print("multipliers:", [str(l) for l in lam])
    print("S positive definite (exact LDL^T):", ok, " pivots:", [float(round(p, 6)) for p in map(float, piv)])
    print("sign of the hypothesis multiplier lam_18:", lam[-1])
