"""D19E-XB on the rlz.py realizations: any a in X, any other context Y, M_y = N_X(y) - a, m_y = m(M_y):
 (i)  <psi_{M_y}|E g_y> = (1/2) s_y (1 - 3 m_y) - (1/2) s_a <g_a|g_y>
 (ii) sum_y |<psi_{M_y}|Eg_y>|^2 / m_y <= sum_{x in X-a} ||Pi_{N_Y(x)} E g_x||^2 <= (1/4) sum_{x in X-a} u_x ."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import rlz
Rs = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations()
e1 = 0; sl1 = sl2 = 1e9; cnt = ncase = 0; rmax = 0
for R in Rs:
    V = R.V; psi = R.psi; d = V.shape[0]; P = np.outer(psi, psi.conj())
    Pis = [V[:, I] @ V[:, I].conj().T for I in R.I]
    E = sum(Pis) - 1.5*np.eye(d) - 1.5*P
    G = V.conj().T @ V; sv = (V.conj().T @ psi).conj(); c = np.abs(sv)**2; u = 1 - 9*c
    for kX in range(3):
        for kY in range(3):
            if kY == kX: continue
            for a in R.I[kX]:
                if c[a] < 1e-12: continue
                lhs = 0
                for y in R.I[kY]:
                    My = [x for x in R.I[kX] if x != a and abs(G[x, y]) > 1e-9]
                    my = sum(c[x] for x in My)
                    psiM = V[:, My] @ sv[My] if My else np.zeros(d, dtype=complex)
                    val = psiM.conj() @ (E @ V[:, y])
                    e1 = max(e1, abs(val - (0.5*sv[y]*(1-3*my) - 0.5*sv[a]*G[a, y]))); cnt += 1
                    if my > 1e-12: lhs += abs(val)**2/my
                mid = 0
                for x in R.I[kX]:
                    if x == a: continue
                    N = [y for y in R.I[kY] if abs(G[x, y]) > 1e-9]
                    mid += np.linalg.norm(V[:, N].conj().T @ (E @ V[:, x]))**2
                rhs = 0.25*sum(u[x] for x in R.I[kX] if x != a)
                sl1 = min(sl1, mid - lhs); sl2 = min(sl2, rhs - mid); ncase += 1
                if rhs > 1e-12: rmax = max(rmax, lhs/rhs)
print("%d (X,a,Y) cases, %d identities; (i) err %.2e; (ii) min slacks %.2e, %.2e; max ratio %.4f" % (ncase, cnt, e1, sl1, sl2, rmax))
