r"""Checks of the round-7 eight3 identities on GENUINE GHZ realizations with |A| = 10, rank one, eight common trine planes
(the referee's twisted splits of H33, round6/verify-connect8/s2_tw.py; |X| = 12..18, nu in (0,1), chi != 0, complex phases).
M_ax = 3 s_a s_x + conj(lam_a) phi_x is computed from s, lam, phi only; N(a), N(x) from the support of G.
Identities tested (a != a', x != x'):
 (3P)  sum_{x in N(a)\N(a')} M_ax conj(M_a'x) = (9 s_a s_a' + conj(lam_a) lam_a')/4
 (SA)  sum_{x in N(a) D N(a')} M_ax conj(M_a'x) = (9 s_a s_a' + conj(lam_a) lam_a')/2
 (SIGN) N N^* = I - (1 - omega) conj(lam) lam^T for N = eps o M (eps = +1 on edges, -1 on non-edges); spectrum of N^*N
 (R)   Xi_{N(a)} y_a = diag(1/3, nu) y_a,  y_a = (3 s_a, lam_a), Xi_N = sum_{x in N} xt_x xt_x^*, xt_x = (s_x, phi_x)
 (C)   Lam_{N(x)} xt_x = (3 s_x, <l|g_x>),  Lam_N = sum_{a in N} y_a y_a^*
 (NEST) if N(a) is contained in N(a') then 9 s_a s_a' + conj(lam_a) lam_a' = 0 (u_a + u_a' = 1)."""
import os, sys, io, contextlib, warnings
warnings.filterwarnings("ignore"); os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
D8 = "/home/user/threecontext/search/minimality_work/round6/verify-connect8"
sys.path.insert(0, D8)
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 3; T = int(sys.argv[2]) if len(sys.argv) > 2 else 40
argv = sys.argv; sys.argv = [os.path.join(D8, "s2_tw.py"), str(seed), "1"]
with contextlib.redirect_stdout(io.StringIO()):
    import s2_tw as tw
sys.argv = argv
rng = tw.rng
W = {}
def rec(k, v):
    v = float(v); o = W.get(k, (-np.inf, 0)); W[k] = (max(o[0], v), o[1] + 1)
def check(V, psi, ctx):
    I = [[i for i, k in enumerate(ctx) if k == m] for m in range(3)]
    G = V.conj().T @ V; adj = abs(G) > 1e-9; np.fill_diagonal(adj, False)
    s = (V.conj().T @ psi).real; c = s * s; uu = 1 - 9 * c; d = len(psi)
    Pi = [V[:, I[m]] @ V[:, I[m]].conj().T for m in range(3)]; P = np.outer(psi, psi.conj())
    E = sum(Pi) - 1.5 * np.eye(d) - 1.5 * P; A = I[0]; VA = V[:, A]
    _, sv, Vh = np.linalg.svd(E @ VA)
    if (sv > 1e-8).sum() != 1: return 0
    l = VA @ Vh[0].conj(); l /= np.linalg.norm(l); h = E @ l; lam = l.conj() @ VA; sA = s[A]
    y = np.vstack([3 * sA, lam])                                    # 2 x 10
    rec("frame sum y y^* = diag(9,1)", abs(y @ y.conj().T - np.diag([9, 1])).max())
    cnt = 0
    for m in (1, 2):
        X = I[m]; PX = Pi[m]; nu = np.linalg.norm(PX @ l) ** 2; v2 = 2 * PX @ h; om = np.linalg.norm(v2) ** 2
        phi = v2.conj() @ V[:, X]; sX = s[X]; lx = l.conj() @ V[:, X]
        M = 3 * np.outer(sA, sX) + np.outer(lam.conj(), phi)
        Gax = G[np.ix_(A, X)]; Nb = adj[np.ix_(A, X)]
        rec("M = G on edges", abs((Gax - M)[Nb]).max())
        eps = np.where(Nb, 1.0, -1.0); Nm = eps * M
        rec("(SIGN) N N^* = I - (1-om) conj(lam) lam^T", abs(Nm @ Nm.conj().T - (np.eye(10) - (1 - om) * np.outer(lam.conj(), lam))).max())
        ev = np.sort(np.linalg.eigvalsh(Nm.conj().T @ Nm)); k = len(X)
        target = np.sort(np.concatenate([np.zeros(k - 10), [om], np.ones(9)]))
        rec("(SIGN) spectrum of N^*N = (0^(|X|-10), omega, 1^9)", abs(ev - target).max())
        xt = np.vstack([sX, phi])                                   # 2 x |X|
        for i in range(10):
            Na = Nb[i]; Xi = xt[:, Na] @ xt[:, Na].conj().T
            rec("(R) Xi_N(a) y_a = diag(1/3,nu) y_a", abs(Xi @ y[:, i] - np.array([1 / 3, nu]) * y[:, i]).max())
            for i2 in range(10):
                if i2 == i: continue
                rhs = 9 * sA[i] * sA[i2] + np.conj(lam[i]) * lam[i2]
                one = Na & ~Nb[i2]; sym = Na ^ Nb[i2]
                rec("(3P) one-sided difference", abs((M[i, one] * M[i2, one].conj()).sum() - rhs / 4))
                rec("(SA) symmetric difference", abs((M[i, sym] * M[i2, sym].conj()).sum() - rhs / 2))
                if not one.any(): rec("(NEST) nested pair: |9ss'+conj(lam)lam'|", abs(rhs)); rec("(NEST) u_a+u_a'-1", abs(uu[A[i]] + uu[A[i2]] - 1))
        for j in range(k):
            Nx = Nb[:, j]; Lam = y[:, Nx] @ y[:, Nx].conj().T
            rec("(C) Lam_N(x) xt_x = (3 s_x, <l|g_x>)", abs(Lam @ xt[:, j] - np.array([3 * sX[j], lx[j]])).max())
        cnt += 1
        summ.append((len(X), round(nu, 3), round(om - nu, 3)))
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
print("realizations", made, "rank-one eight-plane (A,X) pairs", pairs)
a = np.array(summ, float)
if len(a): print("|X| range", a[:, 0].min(), a[:, 0].max(), " nu range %.3f %.3f" % (a[:, 1].min(), a[:, 1].max()), " max chi^2 %.3f" % a[:, 2].max(), " pairs with chi^2>1e-3:", int((a[:, 2] > 1e-3).sum()))
for kk, v in W.items(): print("  %-60s max %.2e (%d)" % (kk, v[0], v[1]))
