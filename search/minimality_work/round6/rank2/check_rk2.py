"""Checks of the rank-two calculus RK2-ID / RK2-HALF (NOTES.md) on synthetic seven-plane rank-two models.
Run: OMP_NUM_THREADS=1 python3 check_rk2.py"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from synth_rk2 import build_general, build_bc, orth, projm, cr

def null_in(Q, M, tol=1e-8):
    if Q.shape[1] == 0: return Q
    u, s, vh = np.linalg.svd(M @ Q); r = int((s > tol).sum())
    return Q @ vh[r:].conj().T

def half_mult(Xp, Yp, tol=1e-7):
    s = np.linalg.svd(Xp.conj().T @ Yp, compute_uv=False)
    return int((np.abs(s - 0.5) < tol).sum()), s

def analyse(M, rng, verbose=True):
    d, psi, P, E = M['d'], M['psi'], M['P'], M['E']
    PA, PY, PZ = M['PA'], M['PB'], M['PC']
    I = np.eye(d)
    err = {}
    err['triple_full'] = abs(np.trace(PA @ PY @ PZ))
    def prime(S):
        return orth(S - np.outer(psi, psi.conj() @ S))
    Ap, Yp, Zp = prime(M['SA']), prime(M['SB']), prime(M['SC'])
    ranks = []
    for S in (M['SA'], M['SB'], M['SC']):
        ev = np.linalg.svd(E @ S, compute_uv=False); ranks.append(int((ev > 1e-8).sum()))
    r = ranks[0]
    U = null_in(Ap, E)                                   # ker E cap A'
    L = orth(Ap - U @ (U.conj().T @ Ap))                 # A' - U
    U0 = null_in(U, PA @ (PY - PZ))
    nt = U0.shape[1]
    PL, PU = projm(L), projm(U)
    # R = (C psi + trine planes)^perp ; trine planes = span(u, p_u), u in U0
    pu = (PY - PZ) @ U0
    Tsp = orth(np.column_stack([psi[:, None], U0, pu]))
    PR = I - projm(Tsp)
    err['L_in_R'] = np.abs(PR @ L - L).max()
    err['R_reduces'] = max(np.abs(PR @ X - X @ PR).max() for X in (PA, PY, PZ))
    # (a) Gram without defect
    for nm, PX in (('Y', PY), ('Z', PZ)):
        err['gram_' + nm] = np.abs(PA @ PX @ PA - (P + PU / 4 + PL @ PX @ PL)).max()
    # (b) triple identity, G = P_L E^2 P_L = P_L/4 + T + T^*
    T = PL @ PY @ PZ @ PL
    err['trL'] = abs(np.trace(T) + 1 / 8)
    G = PL @ E @ E @ PL
    err['G_form'] = np.abs(G - (PL / 4 + T + T.conj().T)).max()
    err['trG'] = abs(np.trace(G) - 0.25)
    Hs = L.conj().T @ (T + T.conj().T) @ L
    evTT = np.linalg.eigvalsh((Hs + Hs.conj().T) / 2)
    # (c) per-vector: E g = E P_L g, |Eg|^2 = zeta^* G zeta  (g in S_A)
    e_c = 0; e_d = 0; e_row = 0
    JY = 2 * PL @ E @ PY @ PL; JZ = 2 * PL @ E @ PZ @ PL
    err['JY'] = np.abs(JY - (PL @ PY @ PL + 2 * T.conj().T)).max()
    err['JZ'] = np.abs(JZ - (PL @ PZ @ PL + 2 * T)).max()
    for _ in range(20):
        g = M['SA'] @ cr(rng, M['SA'].shape[1]); g /= np.linalg.norm(g)
        z = PL @ g
        e_c = max(e_c, np.abs(E @ g - E @ z).max(), abs(np.linalg.norm(E @ g) ** 2 - np.vdot(z, G @ z).real))
        e_d = max(e_d, np.abs(2 * PL @ E @ PY @ g - JY @ z).max(), np.abs(2 * PL @ E @ PZ @ g - JZ @ z).max())
        e_row = max(e_row, abs(2 * np.vdot(g, PY @ E @ g) - np.conj(np.vdot(z, JY @ z))))
    err['Eg_and_Lemma11_form'] = e_c; err['VXstar_g'] = e_d; err['row_lead_term'] = e_row
    # column-side reality form: for g in S_Y, 2<g|E P_L|g> - 2<g|P_L E|g> = 2<th|(P_Z P_L - P_L P_Z)|th>, th = P_R g
    e_col = 0
    for _ in range(20):
        g = M['SB'] @ cr(rng, M['SB'].shape[1]); g /= np.linalg.norm(g)
        th = PR @ g
        lhs = 2 * np.vdot(g, E @ PL @ g) - 2 * np.vdot(g, PL @ E @ g)
        rhs = 2 * np.vdot(th, (PZ @ PL - PL @ PZ) @ th)
        e_col = max(e_col, abs(lhs - rhs))
    err['col_reality_form'] = e_col
    # RK2-HALF: mult of 1/2 in (Y',Z') >= dim ker E cap A' etc.
    kA = null_in(Ap, E).shape[1]; kY = null_in(Yp, E).shape[1]; kZ = null_in(Zp, E).shape[1]
    mYZ, _ = half_mult(Yp, Zp); mAZ, _ = half_mult(Ap, Zp); mAY, sAY = half_mult(Ap, Yp)
    half_ok = (mYZ >= kA) and (mAZ >= kY) and (mAY >= kZ)
    if verbose:
        print("%-34s d=%d ranks(A,Y,Z)=%s n_t=%d  eig(T+T*)=[%.4f, %.4f]  ker(A',Y',Z')=(%d,%d,%d) half-mult(YZ,AZ,AY)=(%d,%d,%d) %s"
              % (M['tag'], d, ranks, nt, evTT[0], evTT[1], kA, kY, kZ, mYZ, mAZ, mAY, "OK" if half_ok else "FAIL"))
    return err, r, nt, evTT, half_ok

if __name__ == "__main__":
    rng = np.random.default_rng(20261224)
    models = []
    for (n, k) in [(4, 2), (5, 2), (6, 2), (5, 3), (6, 3), (6, 4), (7, 4)]:
        for real in (False, True):
            for _ in range(2):
                try:
                    models.append(build_general(n, k, rng, real=real))
                except RuntimeError as ex:
                    print("build failed", n, k, real)
    for x in (10, 11, 12):
        for real in (False, True):
            for wide in (False, True):
                models.append(build_bc(x, rng, real=real, wide=wide))
    worst = {}
    for M in models:
        err, r, nt, ev, ok = analyse(M, rng)
        assert r == 2 and nt == 7, (M['tag'], r, nt)
        assert ev[1] < 0 and ev[0] > -0.25 and ok
        for k_, v in err.items(): worst[k_] = max(worst.get(k_, 0), v)
    print("models:", len(models))
    for k_, v in worst.items(): print("  max err %-22s %.2e" % (k_, v))
