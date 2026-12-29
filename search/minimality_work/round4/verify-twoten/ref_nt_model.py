"""Referee: abstract subspace model of NT's hypotheses (no realization needed): psi, 8 trine planes (kappa = 1/2,
m_j in S_C, p_j perp S_C), a ninth block (l, l') with random kappa, joint complement J, and a random C_T orthogonal
to psi + planes 1..8 (may overlap l, l', J).  Checks NT steps 1, 3, 6 as operator identities:
 E u_j = E v_j = E m_j = 0 (j<=8); tr(Pi_C Pi_A Pi_B) = kappa <l'|P_CT|l>;
 Pi_B E l = (kappa/2 + <l'|P_CT|l>) l';  Pi_A Pi_B Pi_A = P + (1/4) sum_{j<=8} u_j u_j^* + kappa^2 l l^*."""
import numpy as np
rng = np.random.default_rng(5)
worst = 0
for trial in range(200):
    d = 19 + int(rng.integers(1, 8)); I = np.eye(d, dtype=complex)
    U0 = np.linalg.qr(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)))[0]   # random unitary frame
    e = [U0[:, i] for i in range(d)]
    psi = e[0]; kap = rng.uniform(0.01, 0.99)
    u = []; v = []; m = []
    for j in range(8):
        p_, m_ = e[1 + 2 * j], e[2 + 2 * j]
        u.append(np.sqrt(3) / 2 * p_ + m_ / 2); v.append(np.sqrt(3) / 2 * p_ - m_ / 2); m.append(m_)
    p9, m9 = e[17], e[18]
    l = np.sqrt((1 + kap) / 2) * p9 + np.sqrt((1 - kap) / 2) * m9
    lp = np.sqrt((1 + kap) / 2) * p9 - np.sqrt((1 - kap) / 2) * m9
    rest = np.column_stack([p9, m9] + e[19:])            # psi^perp minus planes 1..8
    k = int(rng.integers(1, rest.shape[1] + 1))
    CT = np.linalg.qr(rest @ (rng.normal(size=(rest.shape[1], k)) + 1j * rng.normal(size=(rest.shape[1], k))))[0]
    PA = np.outer(psi, psi.conj()) + sum(np.outer(x, x.conj()) for x in u + [l])
    PB = np.outer(psi, psi.conj()) + sum(np.outer(x, x.conj()) for x in v + [lp])
    PCT = CT @ CT.conj().T
    PC = np.outer(psi, psi.conj()) + sum(np.outer(x, x.conj()) for x in m) + PCT
    P = np.outer(psi, psi.conj()); E = PA + PB + PC - 1.5 * I - 1.5 * P
    e1 = max(np.linalg.norm(E @ x) for x in u + v + m)
    tau = np.vdot(lp, PCT @ l)
    e2 = abs(np.trace(PC @ PA @ PB) - kap * tau)
    e3 = np.linalg.norm(PB @ E @ l - (kap / 2 + tau) * lp)
    e4 = np.abs(PA @ PB @ PA - (P + 0.25 * sum(np.outer(x, x.conj()) for x in u) + kap ** 2 * np.outer(l, l.conj()))).max()
    worst = max(worst, e1, e2, e3, e4)
print("200 random models (d in 20..26, random kappa, random C_T): max error %.1e" % worst)
