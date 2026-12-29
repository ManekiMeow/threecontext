"""Referee's independent checks for d19e (round 9) on the 21 realizations of round3/verify-d20/rlz.py.

Independent construction: U' = span{g_x : x in X - a} minus the line of v = psi - s_a g_a (Prop 3.83(e)), built from an
orthonormal basis by QR, NOT as Pi_X - P - w^w^*.  Overlaps use <u|v> = u^* v.  For every context X, every a in X with
0 < c_a < 1, every other context Y (third context Z):
 (HSID)  <P_U' psi_{M_y}|E g_y> = (1/2)s_y(1-3mu_y) - s_a(1_y - mu_y) beta_y,  beta_y = <g_a|g_y>/2 + <g_a|Pi_Z|g_y>,
         ||P_U' psi_M||^2 = (1-c_a) mu (1-mu)
 (HSB)   sum_y |num|^2/((1-c_a)mu(1-mu)) <= sum_y ||P_U'Eg_y||^2 <= tr(P_U'E^2) = (1/4)sum_{x!=a}u_x - c_a u_a/(4(1-c_a))
         (= 2c_a/(1-c_a) if |X| = 10)
 (XB)    <psi_M|Eg_y> = (1/2)s_y(1-3m_y) - (1/2)s_a<g_a|g_y>;  sum_y |.|^2/m_y <= sum_{x!=a}||Pi_{N_Y(x)}Eg_x||^2
         <= (1/4) sum_{x != a} u_x
 (B2)    for y = b ~ a: ||P_U'Eg_b||^2 = ||Pi_X E g_b||^2 - |<Eg_a|g_b>|^2/(1-c_a) <= u_b/4 - |<Eg_a|g_b>|^2/(1-c_a),
         general column identity s_b(1-3c_a-3m) = 2 s_a (1-mu)<Eg_a|g_b> + 2<E P_U' psi_M|g_b>,
         |<E P_U'psi_M|g_b>| <= ||P_U'psi_M|| min(sqrt(tau (1-c_b)), ||P_U'Eg_b||)  [tau = HS bound]
 (C0g)   z !~ a, N_Z(z) cap N_Z(a) empty  =>  beta_z = 0 and num = (1/2) s_z (1 - 3 mu_z)  (exact)
 (MR)    |X| = 10: every M subset of X - a: k/9 - c_a <= m(M) <= min(k/9, 1 - c_a)
"""
import os, sys, itertools
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import warnings; warnings.filterwarnings("ignore")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import rlz

TOL = 1e-9
Rs = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations()
err = dict(hsid=0, norm=0, tau=0, tau10=0, xb=0, b2f=0, col=0, c0g=0)
slack = dict(hsb1=1e9, hsb2=1e9, xb1=1e9, xb2=1e9, b2u=1e9, b2min=1e9, mr=1e9)
cnt = dict(cases=0, y=0, edges=0, c0g=0, mr=0, ten=0)
maxuse = 0.0
for R in Rs:
    V = R.V; psi = R.psi; d = V.shape[0]
    G = V.conj().T @ V
    s = np.real(V.conj().T @ psi)          # <g_x|psi>, real >= 0 after rephasing
    assert np.abs(np.imag(V.conj().T @ psi)).max() < 1e-12
    c = s ** 2; u = 1 - 9 * c
    Pi = [V[:, I] @ V[:, I].conj().T for I in R.I]
    P = np.outer(psi, psi.conj())
    E = Pi[0] + Pi[1] + Pi[2] - 1.5 * np.eye(d) - 1.5 * P
    adj = np.abs(G) > TOL
    for kX in range(3):
        X = list(R.I[kX])
        for a in X:
            if c[a] < 1e-12 or c[a] > 1 - 1e-12: continue
            others = [x for x in X if x != a]
            Q, _ = np.linalg.qr(V[:, others])                 # orthonormal basis of span{g_x : x != a}
            v = psi - s[a] * V[:, a]; v = Q @ (Q.conj().T @ v); v = v / np.linalg.norm(v)
            PU = Q @ Q.conj().T - np.outer(v, v.conj())
            tau = np.real(np.trace(PU @ E @ E @ PU))
            tauf = 0.25 * sum(u[x] for x in others) - c[a] * u[a] / (4 * (1 - c[a]))
            err['tau'] = max(err['tau'], abs(tau - tauf))
            if len(X) == 10:
                err['tau10'] = max(err['tau10'], abs(tau - 2 * c[a] / (1 - c[a]))); cnt['ten'] += 1
                # (MR) all subsets of X - a
                dsum = sum(1 / 9 - c[x] for x in others)
                assert abs(dsum - c[a]) < 1e-12
                for k in range(0, 10):
                    for M in itertools.combinations(others, k):
                        m = sum(c[x] for x in M)
                        slack['mr'] = min(slack['mr'], m - (k / 9 - c[a]), min(k / 9, 1 - c[a]) - m); cnt['mr'] += 1
            for kY in range(3):
                if kY == kX: continue
                kZ = 3 - kX - kY
                lhs = mid = 0.0; xbl = 0.0
                for y in R.I[kY]:
                    My = [x for x in others if adj[x, y]]
                    m = sum(c[x] for x in My); mu = m / (1 - c[a]); one = 1.0 if adj[a, y] else 0.0
                    psiM = V[:, My] @ s[My] if My else np.zeros(d, dtype=complex)
                    Egy = E @ V[:, y]
                    num = (PU @ psiM).conj() @ Egy
                    beta = 0.5 * G[a, y] + V[:, a].conj() @ (Pi[kZ] @ V[:, y])
                    pred = 0.5 * s[y] * (1 - 3 * mu) - s[a] * (one - mu) * beta
                    err['hsid'] = max(err['hsid'], abs(num - pred)); cnt['y'] += 1
                    nPM = np.linalg.norm(PU @ psiM) ** 2
                    err['norm'] = max(err['norm'], abs(nPM - (1 - c[a]) * mu * (1 - mu)))
                    if 1e-12 < mu < 1 - 1e-12:
                        lhs += abs(pred) ** 2 / ((1 - c[a]) * mu * (1 - mu))
                    PUEgy = PU @ Egy
                    mid += np.linalg.norm(PUEgy) ** 2
                    # XB
                    xnum = psiM.conj() @ Egy
                    err['xb'] = max(err['xb'], abs(xnum - (0.5 * s[y] * (1 - 3 * m) - 0.5 * s[a] * G[a, y])))
                    if m > 1e-12: xbl += abs(xnum) ** 2 / m
                    # C0 general form
                    if not adj[a, y] and not any(adj[w, y] and adj[w, a] for w in R.I[kZ]):
                        err['c0g'] = max(err['c0g'], abs(beta), abs(num - 0.5 * s[y] * (1 - 3 * mu))); cnt['c0g'] += 1
                    # B2 on edges a ~ y
                    if adj[a, y] and c[y] > 1e-12:
                        Ega_gy = (E @ V[:, a]).conj() @ V[:, y]
                        lhsB = np.linalg.norm(PUEgy) ** 2
                        rhsB = np.linalg.norm(Pi[kX] @ Egy) ** 2 - abs(Ega_gy) ** 2 / (1 - c[a])
                        err['b2f'] = max(err['b2f'], abs(lhsB - rhsB))
                        slack['b2u'] = min(slack['b2u'], u[y] / 4 - abs(Ega_gy) ** 2 / (1 - c[a]) - lhsB)
                        colL = s[y] * (1 - 3 * c[a] - 3 * m)
                        colR = 2 * s[a] * (1 - mu) * Ega_gy + 2 * ((E @ (PU @ psiM)).conj() @ V[:, y])
                        err['col'] = max(err['col'], abs(colL - colR))
                        val = abs((E @ (PU @ psiM)).conj() @ V[:, y])
                        bnd = np.sqrt(max(nPM, 0)) * min(np.sqrt(tau * (1 - c[y])), np.sqrt(max(u[y] / 4 - abs(Ega_gy) ** 2 / (1 - c[a]), 0)))
                        slack['b2min'] = min(slack['b2min'], bnd - val); cnt['edges'] += 1
                xmid = 0.0
                for x in others:
                    Nx = [y for y in R.I[kY] if adj[x, y]]
                    xmid += np.linalg.norm(V[:, Nx].conj().T @ (E @ V[:, x])) ** 2
                xr = 0.25 * sum(u[x] for x in others)
                slack['hsb1'] = min(slack['hsb1'], mid - lhs); slack['hsb2'] = min(slack['hsb2'], tau - mid)
                slack['xb1'] = min(slack['xb1'], xmid - xbl); slack['xb2'] = min(slack['xb2'], xr - xmid)
                if tau > 1e-12: maxuse = max(maxuse, lhs / tau)
                cnt['cases'] += 1
print("realizations:", len(Rs), "; (X,a,Y) cases:", cnt['cases'], "; y-instances:", cnt['y'], "; edges a~b:", cnt['edges'],
      "; C0g instances:", cnt['c0g'], "; (a in 10-context):", cnt['ten'], "; MR subsets:", cnt['mr'])
print("max errors:", {k: "%.2e" % v for k, v in err.items()})
print("min slacks:", {k: "%.2e" % v for k, v in slack.items()})
print("max HSB budget use: %.4f" % maxuse)
