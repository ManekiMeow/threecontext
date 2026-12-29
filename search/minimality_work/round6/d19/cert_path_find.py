import os, json; os.environ["OMP_NUM_THREADS"]="1"
import numpy as np, cvxpy as cp
from fractions import Fraction as Fr
from cert_path import CON, MU, build, ldl_positive
def find(fix18, mu=MU):
    lam = cp.Variable(len(CON)); t = cp.Variable()
    S = cp.Constant(np.diag([float(mu), -1., -1., 0, 0, 0, 0]))
    for k, A in enumerate(CON):
        M = np.zeros((7, 7))
        for (i, j), v in A.items():
            if i == j: M[i, i] += v
            else: M[i, j] += v/2; M[j, i] += v/2
        S = S - lam[k]*M
    con = [S - t*np.eye(7) >> 0, lam[0]==lam[1], lam[3]==lam[6], lam[4]==lam[5], lam[7]==lam[10], lam[8]==lam[9], lam[15]==lam[16]]
    if fix18 is not None: con.append(lam[17] == fix18)
    pr = cp.Problem(cp.Maximize(t), con); pr.solve(solver=cp.CLARABEL)
    return pr.value, lam.value
for f in (None, -6.0, -5.5, -6.5):
    v, l = find(f); print(f, "margin", v)
v, l = find(-6.0)
for den in (200, 400, 1000, 2000, 4000, 5000, 10000, 20000):
    lam = [Fr(int(round(x*den)), den) for x in l]
    ok, piv = ldl_positive(build(lam, MU, Fr(0)))
    print(den, ok, float(min(piv)))
    if ok:
        json.dump([str(x) for x in lam], open("cert_path.json", "w")); break
