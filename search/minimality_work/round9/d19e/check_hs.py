"""Checks for entry 3 (HS budget lemma) on the rlz.py realizations, every context A, every a in A with 0<c_a<1,
every other context Y (third context Z):
 (i)  for every y in Y, with M_y = N_A(y) - a, m_y = m(M_y), mu_y = m_y/(1-c_a), 1_y = [a ~ y]:
      <P_U' psi_{M_y}| E g_y> = (1/2) s_y (1 - 3 mu_y) - s_a (1_y - mu_y) [ (1/2)<g_a|g_y> + <g_a|Pi_Z|g_y> ]
 (ii) sum_{y in Y} |<P_U'psi_{M_y}|Eg_y>|^2 / ||P_U'psi_{M_y}||^2 <= sum_y ||P_U' E g_y||^2 <= tau := tr(P_U' E^2),
      ||P_U' psi_M||^2 = (1-c_a) mu (1-mu);  tau = (1/4) sum_{x != a} u_x - c_a u_a/(4(1-c_a))  (3.114(a), T={a}).
"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import rlz
Rs = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations()
e1=e3=e4=0; minsl=1e9; cnt=0; ncase=0; ratio_max=0
for R in Rs:
    V = R.V; psi = R.psi; d = V.shape[0]; P = np.outer(psi, psi.conj())
    Pis = [V[:, I] @ V[:, I].conj().T for I in R.I]
    E = sum(Pis) - 1.5*np.eye(d) - 1.5*P
    G = V.conj().T @ V; sv = (V.conj().T @ psi).conj(); c = np.abs(sv)**2; u = 1-9*c
    for kA in range(3):
        Ap = Pis[kA] - P
        for a in R.I[kA]:
            sa = sv[a]; ca = c[a]
            if ca < 1e-12 or ca > 1-1e-12: continue
            wa = V[:, a] - sa*psi; wa /= np.linalg.norm(wa)
            PU = Ap - np.outer(wa, wa.conj())
            tau = np.real(np.trace(PU @ E @ E @ PU))
            tau2 = 0.25*sum(u[x] for x in R.I[kA] if x != a) - ca*u[a]/(4*(1-ca))
            e4 = max(e4, abs(tau-tau2))
            for kY in range(3):
                if kY == kA: continue
                kZ = 3 - kA - kY
                lhs_sum = 0; mid = 0
                for y in R.I[kY]:
                    if c[y] < 1e-12: continue
                    My = [x for x in R.I[kA] if x != a and abs(G[x, y]) > 1e-9]
                    my = sum(c[x] for x in My); mu = my/(1-ca); one = 1.0 if abs(G[a, y]) > 1e-9 else 0.0
                    psiM = V[:, My] @ sv[My] if My else np.zeros(d, dtype=complex)
                    val = (PU @ psiM).conj() @ (E @ V[:, y])
                    pred = 0.5*sv[y]*(1-3*mu) - sa*(one-mu)*(0.5*G[a, y] + V[:, a].conj() @ Pis[kZ] @ V[:, y])
                    e1 = max(e1, abs(val-pred)); cnt += 1
                    pM = np.linalg.norm(PU @ psiM)**2
                    e3 = max(e3, abs(pM - (1-ca)*mu*(1-mu)))
                    if pM > 1e-12: lhs_sum += abs(val)**2/pM
                    mid += np.linalg.norm(PU @ E @ V[:, y])**2
                ncase += 1
                minsl = min(minsl, tau - mid, mid - lhs_sum)
                if tau > 1e-12: ratio_max = max(ratio_max, lhs_sum/tau)
print("%d (A,a,Y) cases, %d (y) identities, %d realizations" % (ncase, cnt, len(Rs)))
print("(i) identity max err %.2e ; ||P_U'psi_M||^2 formula err %.2e ; tau formula err %.2e" % (e1, e3, e4))
print("(ii) min slack in the two inequalities %.3e ; max ratio (budget used) %.4f" % (minsl, ratio_max))
