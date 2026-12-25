"""Referee checks (independent code) for PRIOR-COLID, DEG1-LINE, DEG1-COL on the 21 rlz.py realizations (genuine GHZ),
in the general forms that need no degree hypothesis:
 * COLID: s_y(1 - 3 f_X(y)) = 2 <g_y|E psi_{N_X(y)}>  (every event y, every other context X)
 * LINE(a): E g_x = -(s_a s_x/(1-c_a)) E g_a + E v_x, v_x = P_U' g_x; sum_{x != a}|E v_x|^2 = tau_a := tr(P_U'E^2)
 * LINE(b): T_ax = 2 s_a s_x/(1-c_a) + <E g_a|E v_x>   (Lemma 1.1 used)
 * LINE(c) general: m(Z_a) <= (1-c_a)^2 u_a tau_a/(16 c_a); 10-event contexts: (1-c_a) u_a/8
 * COL general (edge a ~ b, a in X, b in Y, M = N_X(b) - a):
     s_b(1 - 3c_a - 3m) = 2 s_a (1 - m/(1-c_a)) <g_b|E g_a> + 2 <g_b|E P_U' psi_M>,
     |P_U' psi_M|^2 = m - m^2/(1-c_a),  |<g_b|E P_U' psi_M>| <= sqrt(1-c_b) sqrt(tau_a) |P_U' psi_M|
     and <= (sqrt(u_b)/2)|P_U' psi_M|.
"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import rlz

Rs = rlz.base_realizations() + rlz.extra_realizations() + rlz.split_realizations()
w = dict(colid=0, ncol=0, dec=0, sumv=0, T=0, npair=0, mZ=-np.inf, mZ10=-np.inf, nZ=0,
         col=0, ncolb=0, norm=0, b1=-np.inf, b2=-np.inf, ratio=0)
for R in Rs:
    V = R.V; psi = R.psi; d = V.shape[0]; P = np.outer(psi, psi.conj()); I = np.eye(d)
    Pis = [V[:, J] @ V[:, J].conj().T for J in R.I]
    E = sum(Pis) - 1.5 * I - 1.5 * P
    G = V.conj().T @ V
    s = (psi.conj() @ V).real          # s_x = <psi|g_x> (real >= 0 after fix_phases)
    assert np.abs((psi.conj() @ V).imag).max() < 1e-12
    c = s ** 2; u = 1 - 9 * c
    EV = E @ V
    # COLID
    for ky in range(3):
        for kx in range(3):
            if kx == ky: continue
            for y in R.I[ky]:
                N = [x for x in R.I[kx] if abs(G[x, y]) > 1e-9]
                f = c[N].sum()
                psiN = V[:, N] @ s[N]
                lhs = s[y] * (1 - 3 * f)
                rhs = 2 * (V[:, y].conj() @ (E @ psiN))
                w['colid'] = max(w['colid'], abs(lhs - rhs)); w['ncol'] += 1
    for kx in range(3):
        Y, Z = [k for k in range(3) if k != kx]
        X = R.I[kx]; Xp = Pis[kx] - P
        for a in X:
            if c[a] < 1e-12: continue
            wa = V[:, a] - s[a] * psi; wh = wa / np.linalg.norm(wa)
            PU = Xp - np.outer(wh, wh.conj())
            tau = np.trace(PU @ E @ E).real
            sumv = 0; mZ = 0
            for x in X:
                if x == a: continue
                vx = PU @ V[:, x]
                r = EV[:, x] - (-(s[a] * s[x] / (1 - c[a])) * EV[:, a] + E @ vx)
                w['dec'] = max(w['dec'], np.abs(r).max())
                sumv += np.linalg.norm(E @ vx) ** 2
                T = V[:, a].conj() @ (Pis[Y] @ Pis[Z] + Pis[Z] @ Pis[Y]) @ V[:, x]
                T2 = 2 * s[a] * s[x] / (1 - c[a]) + EV[:, a].conj() @ (E @ vx)
                w['T'] = max(w['T'], abs(T - T2)); w['npair'] += 1
                if T.real <= 1e-13:
                    mZ += c[x]; w['nZ'] += 1
            w['sumv'] = max(w['sumv'], abs(sumv - tau))
            w['mZ'] = max(w['mZ'], mZ - (1 - c[a]) ** 2 * u[a] * tau / (16 * c[a]))
            if len(X) == 10:
                w['mZ10'] = max(w['mZ10'], mZ - (1 - c[a]) * u[a] / 8)
            # COL general form, for every b in the other contexts adjacent to a
            for ky in (Y, Z):
                for b in R.I[ky]:
                    if abs(G[a, b]) <= 1e-9: continue
                    N = [x for x in X if abs(G[x, b]) > 1e-9]
                    M = [x for x in N if x != a]; m = c[M].sum()
                    psiM = V[:, M] @ s[M] if M else np.zeros(d, dtype=complex)
                    pm = PU @ psiM
                    lhs = s[b] * (1 - 3 * c[a] - 3 * m)
                    term = V[:, b].conj() @ (E @ pm)
                    rhs = 2 * s[a] * (1 - m / (1 - c[a])) * (V[:, b].conj() @ EV[:, a]) + 2 * term
                    w['col'] = max(w['col'], abs(lhs - rhs)); w['ncolb'] += 1
                    w['norm'] = max(w['norm'], abs(np.linalg.norm(pm) ** 2 - (m - m ** 2 / (1 - c[a]))))
                    nrm = np.sqrt(max(m - m ** 2 / (1 - c[a]), 0))
                    w['b1'] = max(w['b1'], abs(term) - np.sqrt(1 - c[b]) * np.sqrt(tau) * nrm)
                    w['b2'] = max(w['b2'], abs(term) - np.sqrt(max(u[b], 0)) / 2 * nrm)
                    if np.sqrt(tau) * nrm > 1e-9:
                        w['ratio'] = max(w['ratio'], abs(term) / (np.sqrt(1 - c[b]) * np.sqrt(tau) * nrm))

print("COLID: %d (event, context) pairs, max err %.2e" % (w['ncol'], w['colid']))
print("LINE(a): decomposition max err %.2e; sum |E v_x|^2 = tau_a max err %.2e" % (w['dec'], w['sumv']))
print("LINE(b): %d ordered pairs, max err %.2e" % (w['npair'], w['T']))
print("LINE(c): max [m(Z_a) - (1-c_a)^2 u_a tau_a/(16 c_a)] = %.2e ; 10-event contexts: max [m(Z_a) - (1-c_a)u_a/8] = %.2e ; %d pairs with Re T <= 0"
      % (w['mZ'], w['mZ10'], w['nZ']))
print("COL general identity: %d directed edges, max err %.2e; |P_U'psi_M|^2 formula err %.2e" % (w['ncolb'], w['col'], w['norm']))
print("COL bounds: max [|<g_b|E P_U'psi_M>| - sqrt(1-c_b) sqrt(tau_a)|P_U'psi_M|] = %.2e ; max [... - sqrt(u_b)/2 |P_U'psi_M|] = %.2e ; max ratio %.3f"
      % (w['b1'], w['b2'], w['ratio']))
