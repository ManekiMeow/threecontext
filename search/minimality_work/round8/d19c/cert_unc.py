"""d19c UNC-PAIR: exact dual certificate.
Claim: in any realization (any dimension), if x != x' are events of one context X with no common neighbour in another
context Y, then c_x + c_x' < MU, i.e. u_x + u_x' > 2 - 9 MU.
Vectors 0 psi, 1 x^, 2 x'^, 3 Pi_Y x^, 4 Pi_Z x^, 5 Pi_Y x'^, 6 Pi_Z x'^ (x^ = s_x g_x), G = Re Gram matrix (G >= 0, G00 = 1).
Relations CON (exactly those of round6/d19/cert_path.py without its hypothesis) and the hypothesis G35 = 0
(<Pi_Y x^|Pi_Y x'^> = s_x s_x' sum over common Y-neighbours = 0).
S = MU E00 - E11 - E22 - sum_k lam_k A_k (A_k symmetric matrix of relation k), S positive definite (exact LDL^T over Q)
=> 0 < <S, G> = MU - c_x - c_x'.
usage: python3 cert_unc.py [find]"""
import os, sys, json
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
from fractions import Fraction as Fr
import numpy as np

CON = [
 {(0,1):1,(1,1):-1}, {(0,2):1,(2,2):-1}, {(1,2):1},
 {(0,3):1,(1,1):-1}, {(0,4):1,(1,1):-1}, {(0,5):1,(2,2):-1}, {(0,6):1,(2,2):-1},
 {(1,3):1,(3,3):-1}, {(1,4):1,(4,4):-1}, {(2,5):1,(5,5):-1}, {(2,6):1,(6,6):-1},
 {(1,5):1,(2,3):-1}, {(3,5):1,(2,3):-1}, {(1,6):1,(2,4):-1}, {(4,6):1,(2,4):-1},
 {(3,4):1}, {(5,6):1},
 {(3,5):1}]                      # last: hypothesis (Y-uncovered)
MEANING = ["<psi|x^> = |x^|^2", "<psi|x'^> = |x'^|^2", "<x^|x'^> = 0",
           "<psi|Pi_Y x^> = c_x", "<psi|Pi_Z x^> = c_x", "<psi|Pi_Y x'^> = c_x'", "<psi|Pi_Z x'^> = c_x'",
           "<x^|Pi_Y x^> = |Pi_Y x^|^2", "<x^|Pi_Z x^> = |Pi_Z x^|^2", "<x'^|Pi_Y x'^> = |Pi_Y x'^|^2",
           "<x'^|Pi_Z x'^> = |Pi_Z x'^|^2", "<x^|Pi_Y x'^> = <Pi_Y x^|x'^>", "<Pi_Y x^|Pi_Y x'^> = <Pi_Y x^|x'^>",
           "<x^|Pi_Z x'^> = <Pi_Z x^|x'^>", "<Pi_Z x^|Pi_Z x'^> = <Pi_Z x^|x'^>",
           "<Pi_Y x^|Pi_Z x^> = 0 (triangle-free)", "<Pi_Y x'^|Pi_Z x'^> = 0 (triangle-free)",
           "HYPOTHESIS <Pi_Y x^|Pi_Y x'^> = 0 (no common Y-neighbour)"]
MU = Fr(2163, 10000)   # 0.2163: u + u' > 2 - 9 MU = 0.0533

def mat(A, zero=0):
    M = [[zero]*7 for _ in range(7)]
    for (i, j), v in A.items():
        if i == j: M[i][i] += v
        else: M[i][j] += Fr(v, 2) if isinstance(zero, Fr) else v/2; M[j][i] += Fr(v, 2) if isinstance(zero, Fr) else v/2
    return M

def build(lam, mu):
    S = [[Fr(0)]*7 for _ in range(7)]
    S[0][0] += mu; S[1][1] -= 1; S[2][2] -= 1
    for l, A in zip(lam, CON):
        M = mat(A, Fr(0))
        for i in range(7):
            for j in range(7):
                S[i][j] -= l*M[i][j]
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

def find(mu, den):
    import cvxpy as cp
    lam = cp.Variable(len(CON)); t = cp.Variable()
    S = cp.Constant(np.diag([float(mu), -1., -1., 0, 0, 0, 0]))
    for k, A in enumerate(CON):
        M = np.array(mat(A, 0.0), dtype=float)
        S = S - lam[k]*M
    pr = cp.Problem(cp.Maximize(t), [S - t*np.eye(7) >> 0, lam <= 60, lam >= -60]); pr.solve(solver=cp.CLARABEL)
    print("max min-eigenvalue of S at mu = %s: %.3e" % (mu, pr.value))
    return [Fr(int(round(v*den)), den) for v in lam.value]

if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__)); fn = os.path.join(here, "cert_unc.json")
    if len(sys.argv) > 1 and sys.argv[1] == "find":
        for den in (100, 1000, 10000, 100000, 1000000):
            lam = find(MU, den); ok, piv = ldl_positive(build(lam, MU))
            print("den", den, "ok", ok, "min pivot", float(min(piv)))
            if ok: break
        json.dump({"MU": str(MU), "lam": [str(l) for l in lam]}, open(fn, "w"), indent=1)
    data = json.load(open(fn)); mu = Fr(data["MU"]); lam = [Fr(s) for s in data["lam"]]
    S = build(lam, mu)
    ok, piv = ldl_positive(S)
    print("MU =", mu, "=", float(mu), "  => u + u' >", 2 - 9*mu, "=", float(2 - 9*mu))
    for l, m in zip(lam, MEANING): print("   %12s  %s" % (l, m))
    print("S symmetric:", all(S[i][j] == S[j][i] for i in range(7) for j in range(7)))
    print("S positive definite (exact LDL^T over Q):", ok, " pivots:", [float(p) for p in piv])
    # independent sanity: <S, G> = MU - c - c' on random feasible Gram matrices of the relation space is automatic;
    # check numerically that every relation matrix annihilates a Gram matrix built from an actual realization below.
