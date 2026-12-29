"""Exact dual certificates for several missing ordered paths inside one context (round6/d19, GOOD8).
Arcs (i, j): there is no path x_i - Y - Z - x_j, so <Pi_Y x_i^|Pi_Z x_j^> = 0.  Vectors: psi, x_i^, Pi_Y x_i^, Pi_Z x_i^ (1 + 3m, real part).
Claim: sum_i c_i <= mu.   S = mu E00 - sum E_{x_i x_i} - sum_k lam_k A_k > 0 (exact LDL^T), <S, G> = mu - sum c_i.
usage: python3 cert_multi.py find | python3 cert_multi.py   (verify the stored certificates in cert_multi.json)"""
import os, sys, json; os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"
from fractions import Fraction as Fr
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
CASES = {                                       # name: (m, arcs, mu)
 "pair":             (2, [(0, 1)], Fr(8, 45)),
 "2-star chain":     (3, [(0, 1), (1, 2)], Fr(4, 15)),
 "2-star out":       (3, [(1, 0), (1, 2)], Fr(4, 15)),
 "triangle cyclic":  (3, [(0, 1), (1, 2), (2, 0)], Fr(1, 4)),
 "triangle transit": (3, [(0, 1), (1, 2), (0, 2)], Fr(1, 4)),
}
def constraints(m, arcs):
    """list of dicts {(i,j): coeff}, i <= j, each meaning sum coeff*G_ij = 0"""
    X = lambda i: 1 + i; Y = lambda i: 1 + m + i; Z = lambda i: 1 + 2*m + i
    k = lambda a, b: (min(a, b), max(a, b)); C = []
    for i in range(m):
        C += [{(0, X(i)): 1, (X(i), X(i)): -1}, {(0, Y(i)): 1, (X(i), X(i)): -1}, {(0, Z(i)): 1, (X(i), X(i)): -1}]
        C += [{k(X(i), Y(i)): 1, (Y(i), Y(i)): -1}, {k(X(i), Z(i)): 1, (Z(i), Z(i)): -1}, {k(Y(i), Z(i)): 1}]
        for j in range(m):
            if i < j: C += [{k(X(i), X(j)): 1}]
            if i != j: C += [{k(X(i), Y(j)): 1, k(Y(i), Y(j)): -1}, {k(X(i), Z(j)): 1, k(Z(i), Z(j)): -1}]
    for (i, j) in arcs: C += [{k(Y(i), Z(j)): 1}]
    return C
def build(m, arcs, mu, lam, zero=Fr(0)):
    n = 1 + 3*m; S = [[zero]*n for _ in range(n)]; S[0][0] += mu
    for i in range(m): S[1+i][1+i] -= 1
    for l, A in zip(lam, constraints(m, arcs)):
        for (i, j), v in A.items():
            if i == j: S[i][i] -= l*v
            else: S[i][j] -= l*v/2; S[j][i] -= l*v/2
    return S
def ldl_positive(S):
    n = len(S); M = [r[:] for r in S]; piv = []
    for k in range(n):
        p = M[k][k]; piv.append(p)
        if p <= 0: return False, piv
        for i in range(k+1, n):
            f = M[i][k]/p
            if f != 0:
                for j in range(k, n): M[i][j] -= f*M[k][j]
    return True, piv
def find(m, arcs, mu):
    import cvxpy as cp
    C = constraints(m, arcs); n = 1 + 3*m; lam = cp.Variable(len(C)); t = cp.Variable()
    B = np.zeros((n, n)); B[0, 0] = float(mu)
    for i in range(m): B[1+i, 1+i] = -1
    S = cp.Constant(B)
    for k, A in enumerate(C):
        M = np.zeros((n, n))
        for (i, j), v in A.items():
            if i == j: M[i, i] += v
            else: M[i, j] += v/2; M[j, i] += v/2
        S = S - lam[k]*M
    pr = cp.Problem(cp.Maximize(t), [S - t*np.eye(n) >> 0, cp.abs(lam) <= 40]); pr.solve(solver=cp.CLARABEL)
    for den in (100, 200, 500, 1000, 2000, 5000, 10000, 50000, 200000):
        L = [Fr(int(round(float(v)*den)), den) for v in lam.value]; ok, piv = ldl_positive(build(m, arcs, mu, L))
        if ok: return pr.value, den, L
    return pr.value, None, None
if __name__ == "__main__":
    fn = os.path.join(HERE, "cert_multi.json")
    if len(sys.argv) > 1 and sys.argv[1] == "find":
        out = {}
        for name, (m, arcs, mu) in CASES.items():
            v, den, L = find(m, arcs, mu); print("%-17s margin %.5f denominator %s" % (name, v, den), flush=True)
            if L: out[name] = [str(l) for l in L]
        json.dump(out, open(fn, "w"), indent=0)
    D = json.load(open(fn))
    for name, (m, arcs, mu) in CASES.items():
        ok, piv = ldl_positive(build(m, arcs, mu, [Fr(s) for s in D[name]]))
        print("%-17s sum c <= %-5s (total u >= %-4s): S > 0 exactly: %s, min pivot %.2e" % (name, mu, m - 9*mu, ok, float(min(piv))))
