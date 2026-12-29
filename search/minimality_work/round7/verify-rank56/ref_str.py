"""Referee check of R56-STR / R56-RED / R56-LOSS / R56-DUAL / R56-BLOCK on independently built synthetic subspace models.
Model: C psi + n_t trine planes + m tilted half-cosine planes N_k + R1 (B1, C1 in R1), L a random 2-plane of span(phat_k, k>n_t) + R1,
optionally with tr(P_L Pi_B Pi_C) = -1/8 imposed (triangle-free trace).  Then a RANDOM UNITARY is applied and every object
(U = ker E cap A', L, U_0 = ker(u -> Pi_A p_u), U_1, R, N, R1, B1, C1, Gamma, J) is recomputed from (Pi_A, Pi_B, Pi_C, psi) only."""
import numpy as np, sys
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
P = lambda Q: Q @ Q.conj().T
def orth(M, tol=1e-9):
    u, s, vh = np.linalg.svd(M, full_matrices=False); return u[:, s > tol]
def null(M, tol=1e-9):
    u, s, vh = np.linalg.svd(M); r = (s > tol).sum(); return vh[r:].conj().T
def eig1(Pr, tol=1e-9):  # range of a projector-like PSD matrix: eigenvalue 1 space
    w, v = np.linalg.eigh((Pr + Pr.conj().T) / 2); return v[:, w > 1 - tol]
tn = lambda M: np.abs(np.linalg.eigvalsh((M + M.conj().T) / 2)).sum()
r3 = np.sqrt(3) / 2
def build(m, kC, nR1, gam, impose):
    nt = 7 - m; d = 1 + 2 * nt + 2 * m + nR1; I = np.eye(d, dtype=complex)
    psi = I[:, :1]; u = I[:, 1:8]; ph = I[:, 8:15] if False else None
    # coordinates: psi | u_1..u_7 | phat_1..phat_7 | R1
    u = I[:, 1:8]; ph = I[:, 8:15]; R1 = I[:, 15:15 + nR1]
    b = u / 2 + r3 * ph; c = u / 2 - r3 * ph
    cr = lambda a, bb: rng.normal(size=(a, bb)) + 1j * rng.normal(size=(a, bb))
    B1 = R1 @ orth(cr(nR1, 2)); C1 = R1 @ orth(cr(nR1, kC))
    def mkL(v):
        G = v[:2 * m * 2].reshape(2, m, 2); Jm = v[4 * m:].reshape(2, nR1, 2)
        Lraw = np.vstack([gam * (G[0] + 1j * G[1]), Jm[0] + 1j * Jm[1]])
        Lc = np.zeros((d, 2), dtype=complex); Lc[8 + nt:15, :] = Lraw[:m]; Lc[15:, :] = Lraw[m:]
        return orth(Lc)
    v = rng.normal(size=4 * m + 4 * nR1)
    if impose:
        PB = P(np.hstack([psi, b, B1])); PC = P(np.hstack([psi, c, C1]))
        f = lambda v: np.trace(P(mkL(v)) @ PB @ PC) + 1 / 8
        ok = False
        for it in range(200):
            F = f(v); g = np.array([F.real, F.imag])
            if abs(F) < 1e-14: ok = True; break
            Jac = np.zeros((2, len(v)))
            for i in range(len(v)):
                dd = np.zeros(len(v)); dd[i] = 1e-7; D = (f(v + dd) - f(v - dd)) / 2e-7; Jac[:, i] = D.real, D.imag
            st = -np.linalg.lstsq(Jac, g, rcond=None)[0]; v = v + st * min(1, 0.5 / np.linalg.norm(st))
        if not ok: return None
    L = mkL(v)
    SA = np.hstack([psi, u, L]); SB = np.hstack([psi, b, B1]); SC = np.hstack([psi, c, C1])
    W = np.linalg.qr(cr(d, d))[0]
    return d, W @ psi, W @ SA, W @ SB, W @ SC
err = {}; mx = lambda k, val: err.__setitem__(k, max(err.get(k, -1e300), float(val)))
cnt = 0; rec = []
for t in range(int(sys.argv[2]) if len(sys.argv) > 2 else 24):
    m = 1 + t % 2; kC = 2 + (t // 2) % 3; nR1 = kC + 4; gam = [0.05, 0.2, 0.6, 1.5][(t // 6) % 4]; impose = (t % 4) < 2
    out = build(m, kC, nR1, gam, impose)
    if out is None: print("no convergence", t); continue
    d, psi, SA, SB, SC = out; cnt += 1
    PA, PB, PC, PP = P(SA), P(SB), P(SC), P(psi); Id = np.eye(d); E = PA + PB + PC - 1.5 * Id - 1.5 * PP
    Ap = orth(PA - PP)                                  # A'
    U = Ap @ null(E @ Ap)                               # ker E cap A'
    r = 9 - U.shape[1]
    L = orth((PA - PP - P(U)))
    pu = (PB - PC) @ U                                  # p_u for ONB of U
    U0c = null(PA @ pu); U0 = U @ U0c; nt = U0.shape[1]; U1 = orth(P(U) - P(U0)) if nt < 7 else U[:, :0]
    mm = U1.shape[1]
    mx("rank r - 2", abs(r - 2)); mx("n_t + m - 7", abs(nt + mm - 7)); mx("m - model m", abs(mm - m))
    Uad = np.hstack([U0, U1]); ph = (PB - PC) @ Uad / r3   # phat_k (unit)
    mx("|phat| - 1", np.abs(np.linalg.norm(ph, axis=0) - 1).max())
    T = np.hstack([psi] + [np.hstack([U0[:, k:k + 1], ph[:, k:k + 1]]) for k in range(nt)])
    PR = Id - P(T); Nb = np.hstack([U1, ph[:, nt:]]); PN = P(Nb); PR1 = PR - PN
    for nm, Pr in (("A", PA), ("B", PB), ("C", PC)):
        mx("R reduces Pi_" + nm, np.abs(PR @ Pr - Pr @ PR).max())
    for nm, Pr in (("B", PB), ("C", PC)):
        mx("N reduces Pi_" + nm, np.abs(PN @ Pr - Pr @ PN).max())
    mx("S_A cap R = U1 + L", np.abs(PR @ PA @ PR - P(np.hstack([U1, L]))).max())
    bk = Uad[:, nt:] / 2 + r3 * ph[:, nt:]; ck = Uad[:, nt:] / 2 - r3 * ph[:, nt:]
    B1 = eig1(PR1 @ PB @ PR1); C1 = eig1(PR1 @ PC @ PR1)
    mx("dim B1 - (|B|-8)", abs(B1.shape[1] - (SB.shape[1] - 8))); mx("dim C1 - (|C|-8)", abs(C1.shape[1] - (SC.shape[1] - 8)))
    mx("Pi_B|R = sum bb* + P_B1", np.abs(PR @ PB @ PR - P(bk) - P(B1)).max())
    mx("Pi_C|R = sum cc* + P_C1", np.abs(PR @ PC @ PR - P(ck) - P(C1)).max())
    Gam = ph[:, nt:].conj().T @ L; J = PR1 @ L
    mx("L in span(phat_k>nt)+R1", np.abs(L - P(ph[:, nt:]) @ L - J).max())
    mx("Gamma*Gamma + J*J - 1", np.abs(Gam.conj().T @ Gam + J.conj().T @ J - np.eye(2)).max())
    eps = np.trace(Gam.conj().T @ Gam).real
    mx("eps - sum_u ||Pi_A phat_u||^2 (any ONB of U)", abs(eps - (np.linalg.norm(PA @ (PB - PC) @ U / r3, axis=0) ** 2).sum()))
    tLBC = np.trace(L.conj().T @ PB @ PC @ L); tL11 = np.trace(L.conj().T @ P(B1) @ P(C1) @ L)
    mx("tr(PL PiB PiC) - 3eps/8 - tr(PL PB1 PC1)", abs(tLBC - 3 * eps / 8 - tL11))
    if impose: mx("[imposed] tr(PL PB1 PC1) + 1/8 + 3eps/8", abs(tL11 + 1 / 8 + 3 * eps / 8))
    mx("P_B1 Pi_C - P_B1 P_C1", np.abs(P(B1) @ PC - P(B1) @ P(C1)).max())
    X = (np.sqrt(3) / 4) * (Uad[:, nt:].conj().T @ Uad[:, nt:]) @ Gam   # identity factor, m x 2 in u-coords
    AR = np.hstack([Uad[:, nt:], L])
    YB = PA @ PB @ PA - PA / 4 - 0.75 * PP; YC = PA @ PC @ PA - PA / 4 - 0.75 * PP; YCB = PB @ PC @ PB - PB / 4 - 0.75 * PP
    HBs = L.conj().T @ P(B1) @ L - np.eye(2) / 4; HC = L.conj().T @ PC @ L - np.eye(2) / 4
    blkB = np.block([[np.zeros((mm, mm)), X], [X.conj().T, 4 * X.conj().T @ X + HBs]])
    blkC = np.block([[np.zeros((mm, mm)), -X], [-X.conj().T, HC]])
    mx("Y_B^A block", np.abs(AR.conj().T @ YB @ AR - blkB).max()); mx("Y_C^A block", np.abs(AR.conj().T @ YC @ AR - blkC).max())
    mx("Y_B^A vanishes off A_R", np.abs(YB - P(AR) @ YB @ P(AR)).max()); mx("Y_C^A vanishes off A_R", np.abs(YC - P(AR) @ YC @ P(AR)).max())
    mx("H_C = 4X*X + PL PC1 PL - 1/4", np.abs(HC - (4 * X.conj().T @ X + L.conj().T @ P(C1) @ L - np.eye(2) / 4)).max())
    DAB, DAC, DBC = tn(YB), tn(YC), tn(YCB)
    DBC1 = tn(B1.conj().T @ P(C1) @ B1 - np.eye(B1.shape[1]) / 4)
    mx("D_BC - tr|PB1 PC1 PB1 - 1/4|", abs(DBC - DBC1))
    mx("D_BC* (Q = Pi_C) - D_BC", abs(tn(B1.conj().T @ PC @ B1 - np.eye(2) / 4) - DBC))
    DsAB, DsAC = tn(HBs), tn(HC); X1 = np.linalg.svd(X, compute_uv=False).sum()
    mx("rank Gamma - m", abs(np.linalg.matrix_rank(Gam, tol=1e-9) - mm))
    mx("LOSS: D_AC - D*_AC - 2||X||_1 (<=0)", DAC - DsAC - 2 * X1); mx("LOSS: D*_AC - D_AC (<=0)", DsAC - DAC)
    mx("LOSS: D_AB - D*_AB - 2||X||_1 - 3eps/4 (<=0)", DAB - DsAB - 2 * X1 - 0.75 * eps)
    mx("||X||_1 - (sqrt3/4)sqrt(m eps) (<=0)", X1 - np.sqrt(3) / 4 * np.sqrt(mm * eps))
    mx("RED: Re tr(PL PB1 PiC) - tr(PL PB1 PC1)", abs(np.trace(L.conj().T @ P(B1) @ PC @ L) - tL11))
    # R56-DUAL with true sign operators, several mu
    w, V = np.linalg.eigh(AR.conj().T @ YC @ AR); Wm = V @ np.diag(np.sign(w)) @ V.conj().T
    WLL = Wm[mm:, mm:]; ev, EV = np.linalg.eigh(np.eye(2) - WLL @ WLL); sq = EV @ np.diag(np.sqrt(np.clip(ev, 0, None))) @ EV.conj().T
    wb, Vb = np.linalg.eigh(B1.conj().T @ P(C1) @ B1 - np.eye(2) / 4); WB = B1 @ Vb @ np.diag(np.sign(wb)) @ Vb.conj().T @ B1.conj().T
    Lam1 = P(J) @ P(B1) + P(B1) @ P(J)          # J J* has the same range as P(J) but J J* is not a projector: use J J*
    JJ = J @ J.conj().T; Lam1 = JJ @ P(B1) + P(B1) @ JJ
    mx("tr(Lam1 PC1) + 1/4 + 3eps/4 [imposed]", abs(np.trace(Lam1 @ P(C1)) + 0.25 + 0.75 * eps) if impose else -1)
    for mu in (0, 0.3, 1, 3, 10):
        M = J @ WLL @ J.conj().T + WB - mu * Lam1
        Mp = np.clip(np.linalg.eigvalsh((M + M.conj().T) / 2), 0, None).sum()
        cst = np.trace(Lam1 @ P(C1)).real          # = -1/4 - 3eps/4 when imposed; use the true value in general
        bound = Mp + mu * cst + np.trace(WLL @ (4 * X.conj().T @ X - np.eye(2) / 4)).real + 2 * np.linalg.svd(X @ sq, compute_uv=False).sum() - np.trace(WB).real / 4
        mx("DUAL: D_AC + D_BC - bound (<=0)", DAC + DBC - bound)
    rec.append((m, eps, DAB, DAC, DBC, DsAB, DsAC))
print("models", cnt)
for k, v in err.items(): print("%-55s %.3e" % (k, v))
print("eps range", min(x[1] for x in rec), max(x[1] for x in rec))
# BLOCK lemma on random matrices
worst = 1e9
for t in range(20000):
    k = rng.integers(1, 3); n = rng.integers(2, 5)
    X = (rng.normal(size=(k, n)) + 1j * rng.normal(size=(k, n))) * rng.uniform(0.01, 1)
    H = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)); H = (H + H.conj().T) / 2 * rng.uniform(0.05, 1)
    w, V = np.linalg.eigh(H); eta = rng.uniform(0, 0.5)
    s = np.abs(w) < eta; Ps = V[:, s] @ V[:, s].conj().T; Pb = np.eye(n) - Ps
    Hinv = V[:, ~s] @ np.diag(1 / np.abs(w[~s])) @ V[:, ~s].conj().T if (~s).any() else np.zeros((n, n))
    Y = np.block([[np.zeros((k, k)), X], [X.conj().T, H]])
    rhs = np.abs(w).sum() + 2 * np.linalg.svd(X @ Ps, compute_uv=False).sum() + 2 * np.trace(X @ Pb @ Hinv @ Pb @ X.conj().T).real
    worst = min(worst, rhs - tn(Y))
print("BLOCK: min(rhs - lhs) over 20000 random cases = %.3e" % worst)
