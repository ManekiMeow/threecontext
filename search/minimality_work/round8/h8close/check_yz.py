r"""round8/h8close: checks on GENUINE GHZ realizations with |A| = 10, rank one, eight common trine planes (the
referee's twisted splits of H33, round6/verify-connect8/s2_tw.py, as in round7/eight3/check_sign.py; |X| >= 12,
general tail dimensions |X| - 9).  Tested (y != y' in Y, z in Z; tails t_y = coordinates of P_{Y_R} g_y in an ONB of
Y_R = S_Y cap R, R = (C psi + trine planes)^perp; C = Gram(ONB Y_R, ONB Z_R); L_X = coordinates of P_{X_R} l;
Gam = C + 2 L_Y L_Z^*  (matrix of 1 + 2ll^* between Y_R, Z_R), Gam' = C - 2 L_Y L_Z^*, H = C C^*):
 (HALF)  rigid a, y not ~ a:  sum_{z in N_Z(a)} s_z G_yz = s_y/2  (and Y <-> Z)
 (T2R)   a' rigid, a != a':  sum_{y in N(a) cap N(a')} c_y (3 + r_a conj f_y) = 1/4
 (RTAIL) rigid a: sum_{y in N_Y(a)} s_y t_y = 0
 (YZM)   G_YZ + 2K_YZ = 3 s s^T + t^* Gam t'  (K_YZ = <g_y|Pi_A|g_z>), G o K = 0
 (YZR)   sum_{z in N_Z(y)} G_yz (s_z, t'_z^*) = (s_y, t_y^* C)
 (YZDEG) m(N_Z(y)) = 1/3 - t_y^* Gam (C - Gam P_N)^* t_y/(9 c_y),  P_N = sum_{N_Z(y)} t'_z t'_z^*
 (YZT2)  sum_{z in N_Z(y) cap N_Z(y')} G_yz G_zy' = (3/4) s_y s_y' + t_y^*(H - I/4) t_y'
 (YZSA)  sum_{z in N_Z(y) D N_Z(y')} M_yz conj(M_y'z) = (1/2)[9 s s' + t_y^*(Gam Gam^* + I - Gam' Gam'^*) t_y']
 (YZ3P)  sum_{z in N_Z(y) \ N_Z(y')} G_yz conj(2K_y'z) = (9/4) s s' + (1/4) t_y^* t_y' + 2 t_y^* C L_Z L_Y^* t_y'
 (YZSIGN) N = G - 2K: N N^* = I - t^*(I - Gam' Gam'^*) t
 (PHI0)  column identity c(n-3-U) + (1-U)|phi|^2 = conj(phi)<w_X|g_x> and phi_x != 0 whenever A has <= 2 rigid events
         (not testable: genuine ones have 8 rigid events; we report min |phi_x| for information)."""
import os, sys, io, contextlib, warnings
warnings.filterwarnings("ignore"); os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
D8 = "/home/user/threecontext/search/minimality_work/round6/verify-connect8"
sys.path.insert(0, D8)
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 3; T = int(sys.argv[2]) if len(sys.argv) > 2 else 30
argv = sys.argv; sys.argv = [os.path.join(D8, "s2_tw.py"), str(seed), "1"]
with contextlib.redirect_stdout(io.StringIO()):
    import s2_tw as tw
sys.argv = argv
rng = tw.rng
W = {}
def rec(k, v):
    v = float(v); o = W.get(k, (-np.inf, 0)); W[k] = (max(o[0], v), o[1] + 1)
def onb(M, tol=1e-9):
    U, sv, _ = np.linalg.svd(M, full_matrices=False); return U[:, sv > tol]
def check(V, psi, ctx):
    I = [[i for i, k in enumerate(ctx) if k == m] for m in range(3)]
    G = V.conj().T @ V; adj = abs(G) > 1e-9; np.fill_diagonal(adj, False)
    s = (V.conj().T @ psi).real; c = s * s; uu = 1 - 9 * c; d = len(psi)
    Pi = [V[:, I[m]] @ V[:, I[m]].conj().T for m in range(3)]; P = np.outer(psi, psi.conj())
    E = sum(Pi) - 1.5 * np.eye(d) - 1.5 * P; A = I[0]; VA = V[:, A]
    _, sv, Vh = np.linalg.svd(E @ VA)
    if (sv > 1e-8).sum() != 1: return 0
    l = VA @ Vh[0].conj(); l /= np.linalg.norm(l); h = E @ l; lam = l.conj() @ VA; sA = s[A]
    # U = ker E cap A', trine planes span(U, (Pi_Y - Pi_Z)U); need eight planes (kappa = 0)
    Ap = Pi[0] - P - np.outer(l, l.conj()); U = onb(Ap)
    if U.shape[1] != 8: return 0
    pU = (Pi[1] - Pi[2]) @ U
    if abs(Pi[0] @ pU).max() > 1e-8: return 0          # seven planes: skip
    Tr = onb(np.column_stack([psi, U, pU])); PR = np.eye(d) - Tr @ Tr.conj().T
    rig = [i for i in range(10) if uu[A[i]] < 1e-12]
    cnt = 0
    Rb = {}
    for m in (1, 2):
        X = I[m]; XR = onb(PR @ Pi[m] @ PR)                  # ONB of X_R = S_X cap R (R reduces Pi_X)
        rec("dim X_R = |X| - 9", abs(XR.shape[1] - (len(X) - 9)))
        Rb[m] = XR
        tX = XR.conj().T @ V[:, X]                            # tails, (|X|-9) x |X|
        sX = s[X]; Nb = adj[np.ix_(A, X)]
        nu = np.linalg.norm(Pi[m] @ l) ** 2; v2 = 2 * Pi[m] @ h; phi = v2.conj() @ V[:, X]
        for i in rig:
            Na = Nb[i]
            rec("(RTAIL) rigid a: |sum_{N_X(a)} s_x t_x|", abs(tX[:, Na] @ sX[Na]).max())
            rec("(RTAIL) rigid a: |sum_{N_X(a)} s_x phi_x|", abs((sX[Na] * phi[Na]).sum()))
            for i2 in range(10):
                if i2 == i: continue
                Cc = Na & Nb[i2]; ra = lam[i2] / sA[i2]; fx = phi / sX
                rec("(T2R) sum_{N(a) cap N(a_rig)} c(3 + r_a conj f) = 1/4", abs((c[X][Cc] * (3 + ra * np.conj(fx[Cc]))).sum() - .25))
                if i2 in rig: rec("(Thm3.1) rigid pair: common mass 1/12", abs(c[X][Cc].sum() - 1 / 12))
        # HALF: rigid a, x in X not adjacent to a: sum_{w in N_W(a)} s_w G_xw = s_x/2 (W the other context)
        Wc = I[3 - m]; NbW = adj[np.ix_(A, Wc)]
        for i in rig:
            for jx, x in enumerate(X):
                if Nb[i, jx]: continue
                val = sum(s[w] * G[x, w] for jw, w in enumerate(Wc) if NbW[i, jw])
                rec("(HALF) sum_{N_W(a)} s_w G_xw = s_x/2", abs(val - s[x] / 2))
        cnt += 1
        for jx in range(len(X)): rec("[info] -min |phi_x| (genuine: 8 rigid, PHI0 not applicable)", -abs(phi[jx]))
    # YZ calculus
    Y, Z = I[1], I[2]; YR, ZR = Rb[1], Rb[2]
    tY = YR.conj().T @ V[:, Y]; tZ = ZR.conj().T @ V[:, Z]; sY, sZ = s[Y], s[Z]
    Cm = YR.conj().T @ ZR; LY = YR.conj().T @ l; LZ = ZR.conj().T @ l
    Gam = Cm + 2 * np.outer(LY, LZ.conj()); Gp = Cm - 2 * np.outer(LY, LZ.conj()); H = Cm @ Cm.conj().T
    GYZ = G[np.ix_(Y, Z)]; KYZ = V[:, Y].conj().T @ Pi[0] @ V[:, Z]; Nyz = adj[np.ix_(Y, Z)]
    M = 3 * np.outer(sY, sZ) + tY.conj().T @ Gam @ tZ
    rec("(YZM) G + 2K = 3ss^T + t^* Gam t'", abs(GYZ + 2 * KYZ - M).max())
    rec("(YZM) G o K = 0", abs(GYZ * KYZ).max())
    Nm = GYZ - 2 * KYZ
    rec("(YZSIGN) N N^* = I - t^*(I - Gam'Gam'^*)t", abs(Nm @ Nm.conj().T - (np.eye(len(Y)) - tY.conj().T @ (np.eye(YR.shape[1]) - Gp @ Gp.conj().T) @ tY)).max())
    for jy in range(len(Y)):
        Nz = Nyz[jy]
        lhs0 = (GYZ[jy, Nz] * sZ[Nz]).sum(); lhs1 = GYZ[jy, Nz] @ tZ[:, Nz].conj().T
        rec("(YZR) first comp", abs(lhs0 - sY[jy])); rec("(YZR) tail comp", abs(lhs1 - tY[:, jy].conj() @ Cm).max())
        PN = tZ[:, Nz] @ tZ[:, Nz].conj().T; ty = tY[:, jy]
        pred = 1 / 3 - (ty.conj() @ Gam @ (Cm - Gam @ PN).conj().T @ ty) / (9 * c[Y[jy]])
        rec("(YZDEG) m(N_Z(y)) formula", abs(c[Z][Nz].sum() - pred))
        for jy2 in range(len(Y)):
            if jy2 == jy: continue
            Cc = Nz & Nyz[jy2]; ty2 = tY[:, jy2]
            rec("(YZT2)", abs((GYZ[jy, Cc] * GYZ[jy2, Cc].conj()).sum() - (.75 * sY[jy] * sY[jy2] + ty.conj() @ (H - np.eye(len(ty)) / 4) @ ty2)))
            Dl = Nz ^ Nyz[jy2]
            rec("(YZSA)", abs((M[jy, Dl] * M[jy2, Dl].conj()).sum() - .5 * (9 * sY[jy] * sY[jy2] + ty.conj() @ (Gam @ Gam.conj().T + np.eye(len(ty)) - Gp @ Gp.conj().T) @ ty2)))
            one = Nz & ~Nyz[jy2]
            rec("(YZ3P)", abs((GYZ[jy, one] * np.conj(2 * KYZ[jy2, one])).sum() - (2.25 * sY[jy] * sY[jy2] + .25 * ty.conj() @ ty2 + 2 * ty.conj() @ Cm @ np.outer(LZ, LY.conj()) @ ty2)))
    return cnt
summ = []; made = 0; pairs = 0
for t in range(T):
    real = rng.random() < .35; mode = t % 3; LB, LC = tw.I0[1], tw.I0[2]
    if mode == 0:
        SB = sorted(rng.permutation(LB)[:rng.integers(1, 7)]); SC = sorted(rng.permutation(LC)[:rng.integers(1, 7)]); eX = None
    elif mode == 1:
        cc = int(rng.choice(tw.NC)); SC = [cc]; SB = [b for b in LB if tw.adjH[b, cc]]; b = int(rng.choice(tw.NB)); SB = sorted(set(SB + [b]))
        SC = sorted(set(SC + [z for z in LC if tw.adjH[b, z]])); eX = None
    else:
        eX = int(rng.integers(1, 3)); full4 = tw.NB if eX == 1 else tw.NC
        other = list(rng.permutation(LC if eX == 1 else LB)[:rng.integers(0, 6)]); extra = list(rng.permutation(LB if eX == 1 else LC)[:rng.integers(0, 3)])
        S1 = sorted(set(full4 + extra)); SB, SC = (S1, sorted(other)) if eX == 1 else (sorted(other), S1)
    o = tw.build(SB, SC, real, eX, full=rng.random() < .3)
    if o is None: continue
    made += 1; pairs += check(*o)
print("seed", seed, "realizations", made, "eight-plane (A,X) pairs checked", pairs)
for kk, v in W.items(): print("  %-66s max %.2e (%d)" % (kk, v[0], v[1]))
