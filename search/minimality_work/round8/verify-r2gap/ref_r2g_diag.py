"""Referee (round 8, r2gap): independent checks of RG-SYM, RG-LIN, RG-RELAX, R2G-AB, R2G-TOP-INEQ on the round-7 referee's
independent builder (verify-rank56/ref_str.py: models rotated by a random unitary, every object recomputed from the projectors)."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
src = open("/home/user/threecontext/search/minimality_work/round7/verify-rank56/ref_str.py").read().split("err = {}")[0]
sys.argv = ["x", sys.argv[1] if len(sys.argv) > 1 else "7"]
exec(src)
err = {}; mx = lambda k, val: err.__setitem__(k, max(err.get(k, -1e300), float(val)))
H = lambda M: M.conj().T
cnt = 0; tops = []
NT = int(os.environ.get("NMOD", "24"))
for t in range(NT):
    m = 1 + t % 2; kC = 2 + (t // 2) % 3; nR1 = kC + 4; gam = [0.05, 0.2, 0.6, 1.5][(t // 6) % 4]; impose = (t % 4) < 2
    out = build(m, kC, nR1, gam, impose)
    if out is None: print("no convergence", t); continue
    d, psi, SA, SB, SC = out; cnt += 1
    PA, PB, PC, PP = P(SA), P(SB), P(SC), P(psi); Id = np.eye(d); E = PA + PB + PC - 1.5 * Id - 1.5 * PP
    Ap = orth(PA - PP); U = Ap @ null(E @ Ap); L = orth(PA - PP - P(U))
    pu = (PB - PC) @ U; U0 = U @ null(PA @ pu); nt = U0.shape[1]; U1 = orth(P(U) - P(U0)); mm = U1.shape[1]
    Uad = np.hstack([U0, U1]); ph = (PB - PC) @ Uad / r3
    T = np.hstack([psi] + [np.hstack([U0[:, k:k + 1], ph[:, k:k + 1]]) for k in range(nt)])
    PR = Id - P(T); Nb = np.hstack([U1, ph[:, nt:]]); PN = P(Nb); PR1 = PR - PN
    bk = Uad[:, nt:] / 2 + r3 * ph[:, nt:]; ck = Uad[:, nt:] / 2 - r3 * ph[:, nt:]
    B1 = eig1(PR1 @ PB @ PR1); C1 = eig1(PR1 @ PC @ PR1); k = C1.shape[1]
    pht = ph[:, nt:]
    Gam = H(pht) @ L; J = PR1 @ L; eps = np.trace(H(Gam) @ Gam).real
    # RG-SYM
    for nm, Pr, Y1 in (("B", PB, B1), ("C", PC, C1)):
        mx("RG-SYM L*Pi_%s L = L*Qh L" % nm, np.abs(H(L) @ Pr @ L - H(L) @ (0.75 * P(pht) + P(Y1)) @ L).max())
        mx("RG-SYM H_%s = (3/4)G*G + J*P_Y1 J - 1/4" % nm, np.abs(H(L) @ Pr @ L - np.eye(2) / 4 - (0.75 * H(Gam) @ Gam + H(J) @ P(Y1) @ J - np.eye(2) / 4)).max())
    # RG-LIN
    BR = np.hstack([bk, B1]); CR = np.hstack([ck, C1])
    ThBA = PB @ PA @ PB - PB / 4 - 0.75 * PP; ThCA = PC @ PA @ PC - PC / 4 - 0.75 * PP
    e1 = np.abs(ThBA - (P(BR) @ P(L) @ P(BR) - P(B1) / 4)).max(); mx("RG-LIN Theta_BA = P_BR P_L P_BR - P_B1/4 (full matrix)", e1)
    wv = np.sort(np.linalg.eigvalsh(PR1 @ PB @ PR1)); gap = 1 - wv[wv < 1 - 1e-9].max()
    BRd = eig1(PR @ PB @ PR); e2 = np.abs(ThBA - (P(BRd) @ P(L) @ P(BRd) - (P(BRd) - P(bk)) / 4)).max()
    print("model %2d m=%d k=%d gam=%.2f eps=%.2e: full-matrix err %.1e, gap below 1 in PR1 PB PR1 %.1e, err with B_R = eig1(PR PB PR) %.1e" % (t, m, kC, gam, eps, e1, gap, e2))
    mx("RG-LIN Theta_CA = P_CR P_L P_CR - P_C1/4 (full matrix)", np.abs(ThCA - (P(CR) @ P(L) @ P(CR) - P(C1) / 4)).max())
    Nop = J @ H(J)
    YB = r3 * P(B1) @ J @ H(Gam)          # C^m -> space, supported in B1
    blk = np.block([[0.75 * Gam @ H(Gam), H(YB) @ B1], [H(B1) @ YB, H(B1) @ (P(B1) @ Nop @ P(B1)) @ B1 - np.eye(2) / 4]])
    mx("RG-LIN block form in basis (b_k, B1)", np.abs(H(BR) @ ThBA @ BR - blk).max())
    mx("RG-LIN ||Y_B||_HS^2 = (3/4)tr(P_B1(N-N^2))", abs(np.linalg.norm(YB) ** 2 - 0.75 * np.trace(P(B1) @ (Nop - Nop @ Nop)).real))
    YAB = PA @ PB @ PA - PA / 4 - 0.75 * PP; YAC = PA @ PC @ PA - PA / 4 - 0.75 * PP
    DAB, DAC = tn(YAB), tn(YAC)
    mx("RG-LIN tr|Theta_BA| = D_AB", abs(tn(ThBA) - DAB)); mx("RG-LIN tr|Theta_CA| = D_AC + (k-2)/4", abs(tn(ThCA) - DAC - (k - 2) / 4))
    # RG-RELAX
    FB = np.hstack([r3 * pht, B1]); FC = np.hstack([-r3 * pht, C1])
    MB = H(FB) @ P(L) @ FB - np.diag([0] * mm + [0.25] * 2); MC = H(FC) @ P(L) @ FC - np.diag([0] * mm + [0.25] * k)
    mx("RG-RELAX D_AB formula", abs(tn(MB) - DAB)); mx("RG-RELAX D_AC formula", abs(tn(MC) - (k - 2) / 4 - DAC))
    con = np.trace(P(L) @ P(B1) @ P(C1)).real + 0.375 * np.trace(P(L) @ P(pht)).real
    if impose: mx("RG-RELAX constraint (imposed models) + 1/8", abs(con + 0.125))
    # R2G-AB
    X = (np.sqrt(3) / 4) * Gam; sv = np.linalg.svd(X, compute_uv=False)
    cpl = np.block([[np.zeros((mm, mm)), X], [H(X), 4 * H(X) @ X]])
    mx("R2G-AB exact trace norm", abs(tn(cpl) - 2 * (sv * np.sqrt(1 + 4 * sv ** 2)).sum()))
    HBs = H(L) @ P(B1) @ L - np.eye(2) / 4
    mx("R2G-AB D_AB - D*_AB - 2 sum s sqrt(1+4s^2) (<=0)", DAB - tn(HBs) - 2 * (sv * np.sqrt(1 + 4 * sv ** 2)).sum())
    mx("R2G-AB 2 sum s sqrt(1+4s^2) - sqrt((3/4)eps(m+3eps/4)) (<=0)", 2 * (sv * np.sqrt(1 + 4 * sv ** 2)).sum() - np.sqrt(0.75 * eps * (mm + 0.75 * eps)))
    # R2G-TOP-INEQ
    kap = np.linalg.svd(H(B1) @ C1, compute_uv=False); dd = np.abs(kap - 0.5); x_, y_ = dd.min(), dd.max(); q2 = (dd ** 2).sum()
    g = np.sort(np.linalg.eigvalsh(H(Gam) @ Gam)); tt = -np.trace(P(L) @ P(B1) @ P(C1)).real
    amax, amin = 0.25 - x_ ** 2, 0.25 - y_ ** 2
    mx("TOP von Neumann: 2t - (1-g1)amax - (1-g2)amin (<=0, all models)", 2 * tt - (1 - g[0]) * amax - (1 - g[1]) * amin)
    if impose:
        mx("TOP-INEQ eps(1-y^2) - (1/4 - q^2) (<=0, imposed)", eps * (1 - y_ ** 2) - (0.25 - q2)); tops.append((eps, eps * (1 - y_ ** 2) - (0.25 - q2)))
    mx("D_BC = sum|kappa^2-1/4|", abs(tn(PB @ PC @ PB - PB / 4 - 0.75 * PP) - np.abs(kap ** 2 - 0.25).sum()))
print("models", cnt)
for kk, v in err.items(): print("%-70s %.3e" % (kk, v))
print("imposed models: eps range %.4f..%.4f, max TOP-INEQ lhs-rhs %.3e" % (min(a for a, b in tops), max(a for a, b in tops), max(b for a, b in tops)))
