"""Checks for entry 1 (refined DEG1-NB) on the rlz.py realizations (all directed edges a~b, any contexts):
 (i)  the identity s_b(1-3c_a-3m) = 2 s_a(1-m/(1-c_a))<Eg_a|g_b> + 2<E P_U' psi_M|g_b> (3.116(e), general form);
 (ii) ||P_U' E g_b||^2 = ||Pi_A E g_b||^2 - |<Eg_a|g_b>|^2/(1-c_a) <= u_b/4 - |<Eg_a|g_b>|^2/(1-c_a)
      (S_A = C psi + C w^_a + U' orthogonally, <psi|Eg_b> = 0, <w^_a|Eg_b> = <Eg_a|g_b>/sqrt(1-c_a));
 (iii) |<E P_U' psi_M|g_b>| <= ||P_U'psi_M|| * min( ||E P_U'|| sqrt(1-c_b), ||P_U' E g_b|| );
 (iv) ||P_U' psi_M||^2 = m - m^2/(1-c_a)  and  m(M) >= k/9 - (sum over X-a of (1/9 - c_x)) [trivial].
"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import rlz
Rs = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations()
e1=e2=e4=0; slack3=1e9; cnt=0; tight=0
for R in Rs:
    V = R.V; psi = R.psi; d = V.shape[0]; P = np.outer(psi, psi.conj())
    Pis = [V[:, I] @ V[:, I].conj().T for I in R.I]
    E = sum(Pis) - 1.5*np.eye(d) - 1.5*P
    G = V.conj().T @ V; sv = (V.conj().T @ psi).conj()
    for kx in range(3):
        Xp = Pis[kx] - P
        for ky in range(3):
            if ky == kx: continue
            for b in R.I[ky]:
                N = [x for x in R.I[kx] if abs(G[x, b]) > 1e-9]
                cb = abs(sv[b])**2
                for a in N:
                    sa = sv[a]; ca = abs(sa)**2
                    if ca < 1e-12 or ca > 1 - 1e-12: continue
                    wa = V[:, a] - sa*psi; wa /= np.linalg.norm(wa)
                    PU = Xp - np.outer(wa, wa.conj())
                    M = [x for x in N if x != a]; m = sum(abs(sv[x])**2 for x in M)
                    psiM = V[:, M] @ sv[M] if M else np.zeros(d, dtype=complex)
                    Ega_gb = (E @ V[:, a]).conj() @ V[:, b]
                    lhs = np.conj(sv[b]) * (1 - 3*ca - 3*m)
                    rhs = 2*np.conj(sa)*(1 - m/(1 - ca))*Ega_gb + 2*((E @ (PU @ psiM)).conj() @ V[:, b])
                    e1 = max(e1, abs(lhs-rhs))
                    Egb = E @ V[:, b]
                    t1 = np.linalg.norm(PU @ Egb)**2; t2 = np.linalg.norm(Pis[kx] @ Egb)**2 - abs(Ega_gb)**2/(1-ca)
                    e2 = max(e2, abs(t1-t2)); ub = 1 - 9*cb
                    assert t2 <= ub/4 + 1e-12
                    val = abs((E @ (PU @ psiM)).conj() @ V[:, b])
                    nE = np.linalg.norm(E @ PU, 2)
                    bnd = np.linalg.norm(PU @ psiM) * min(nE*np.sqrt(1-cb), np.sqrt(max(ub/4 - abs(Ega_gb)**2/(1-ca), 0)))
                    slack3 = min(slack3, bnd - val); cnt += 1
                    if bnd - val < 1e-9: tight += 1
                    e4 = max(e4, abs(np.linalg.norm(PU @ psiM)**2 - (m - m**2/(1-ca))))
print("%d directed edges, %d realizations" % (cnt, len(Rs)))
print("(i) identity max err %.2e; (ii) max err %.2e; (iv) max err %.2e" % (e1, e2, e4))
print("(iii) min slack %.3e (cases with slack < 1e-9: %d)" % (slack3, tight))
