"""Referee (round 9, h8k): event-level tests with chi != 0 on GENUINE realizations (the round-6 referee's twisted
splits of H33, round6/verify-connect8/s2_tw.py; rank-one 10-context A with eight common trine planes, |X| = 12..18).
In the rlz.py test realizations chi = 0, so cross_x vanishes there; here it does not.
Tests (own code; only s, lam, phi, l, the support of G are used):
 (C2)   <l|g_x> = 3 s_x R_x + U_x phi_x,  R_x = sum_{a in N_A(x)} s_a lam_a
 (CS)   s_x R_x conj(phi_x) = -c_x delta_x/3 (real), delta_x = n_x - 3 - U_x   (COL-CS)
 (CR)   4 Re(conj(P)(phi - P)) = 4U(1-U)|phi|^2 - 4 c delta (1-2U) - 36 c |R|^2, P = <l|g_x>
 (SPL)  K1-SPLIT general form: for a rigid a1 and a != a1: sum_{N(a) cap N(a1)} c_x conj(w_ax) = 1/4,
        sum_{N(a) - N(a1)} c_x conj(w_ax) = 3/4, conj(w_ax) = 3 + conj(r_a) f_x
 (TW)   K1-TWIN general form: if N(a) cap N(a1) = {x} then conj(r_a) f_x = 1/(4c_x) - 3."""
import os, sys, io, contextlib, warnings
warnings.filterwarnings("ignore"); os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
D8 = "/home/user/threecontext/search/minimality_work/round6/verify-connect8"
sys.path.insert(0, D8)
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 21; T = int(sys.argv[2]) if len(sys.argv) > 2 else 40
argv = sys.argv; sys.argv = [os.path.join(D8, "s2_tw.py"), str(seed), "1"]
with contextlib.redirect_stdout(io.StringIO()):
    import s2_tw as tw
sys.argv = argv
rng = tw.rng
W = {}
def rec(k, v):
    v = float(v); o = W.get(k, (-np.inf, 0)); W[k] = (max(o[0], v), o[1] + 1)
info = {"max |cross|": 0.0, "max chi^2": 0.0, "twin singles": 0, "rigid a1 pairs": 0}
def check(V, psi, ctx):
    I = [[i for i, k in enumerate(ctx) if k == m] for m in range(3)]
    G = V.conj().T @ V; adj = abs(G) > 1e-9; np.fill_diagonal(adj, False)
    s = (V.conj().T @ psi).real; c = s * s; uu = 1 - 9 * c; d = len(psi)
    Pi = [V[:, I[m]] @ V[:, I[m]].conj().T for m in range(3)]; P0 = np.outer(psi, psi.conj())
    E = sum(Pi) - 1.5 * np.eye(d) - 1.5 * P0; A = I[0]; VA = V[:, A]
    _, sv, Vh = np.linalg.svd(E @ VA)
    if (sv > 1e-8).sum() != 1: return 0
    l = VA @ Vh[0].conj(); l /= np.linalg.norm(l); h = E @ l; lam = l.conj() @ VA; sA = s[A]; cA = c[A]; uA = uu[A]
    cnt = 0
    for m in (1, 2):
        X = I[m]; PX = Pi[m]; nu = np.linalg.norm(PX @ l) ** 2; v2 = 2 * PX @ h; om = np.linalg.norm(v2) ** 2
        info["max chi^2"] = max(info["max chi^2"], om - nu)
        phi = v2.conj() @ V[:, X]; sX = s[X]; cX = c[X]; Pl = l.conj() @ V[:, X]
        Nb = adj[np.ix_(A, X)]
        for j in range(len(X)):
            Na = Nb[:, j]; n = int(Na.sum()); U = uA[Na].sum(); dl = n - 3 - U
            R = (sA[Na] * lam[Na]).sum()
            rec("(C2) <l|g_x> - (3 s_x R_x + U_x phi_x)", abs(Pl[j] - (3 * sX[j] * R + U * phi[j])))
            w = sX[j] * R * np.conj(phi[j])
            rec("(CS) |s R conj(phi) + c delta/3|", abs(w + cX[j] * dl / 3))
            cr = 4 * (np.conj(Pl[j]) * (phi[j] - Pl[j])).real
            f = 4 * U * (1 - U) * abs(phi[j]) ** 2 - 4 * cX[j] * dl * (1 - 2 * U) - 36 * cX[j] * abs(R) ** 2
            rec("(CR) cross formula residual", abs(cr - f)); info["max |cross|"] = max(info["max |cross|"], abs(cr))
        r = lam / sA; fx = phi / sX
        for a1 in range(10):
            if uA[a1] > 1e-12: continue
            for a in range(10):
                if a == a1: continue
                info["rigid a1 pairs"] += 1
                wbar = 3 + np.conj(r[a]) * fx
                com = Nb[a] & Nb[a1]; rest = Nb[a] & ~Nb[a1]
                rec("(SPL) X_1 part - 1/4", abs((cX * wbar)[com].sum() - .25))
                rec("(SPL) X_0 part - 3/4", abs((cX * wbar)[rest].sum() - .75))
                if com.sum() == 1:
                    jx = int(np.flatnonzero(com)[0]); info["twin singles"] += 1
                    rec("(TW) conj(r_a) f_x - (1/(4c_x) - 3)", abs(np.conj(r[a]) * fx[jx] - (1 / (4 * cX[jx]) - 3)))
        cnt += 1
    return cnt
made = 0; pairs = 0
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
print("seed", seed, "realizations", made, "rank-one eight-plane (A,X) pairs", pairs)
print("info:", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in info.items()})
for kk, v in W.items(): print("  %-50s max %.2e (%d)" % (kk, v[0], v[1]))
