"""Referee checks (own code) for R6-Z9, R6-ORDFORM, R6-FAR, R6-PINT/COV, R6-SIG."""
import os, sys, itertools, warnings; warnings.filterwarnings("ignore")
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases, split, blow, blowup, h33, certified, edges_between, check_real
rng = np.random.default_rng(77); cn = lambda *s: rng.normal(size=s) + 1j*rng.normal(size=s)
def orth(M): return np.linalg.qr(M)[0]
def ctx(d, r, psi):
    """random context: r orthonormal vectors whose span contains psi, all overlaps positive"""
    B = cn(d, r-1); B -= np.outer(psi, psi.conj() @ B); B = orth(np.column_stack([psi, B])); s = np.sqrt(rng.dirichlet(3*np.ones(r)))
    U = orth(np.column_stack([s, cn(r, r-1)])); U = U*(s @ U[:, 0].conj()) if False else U; U[:, 0] = s
    V = B @ U.conj().T                                     # <psi|g_x> = conj(U[x,0]) = s_x
    return V, (V.conj().T @ psi).real
print("== Z9")
e = dict(rank_gap=9, s10=0, ker=0, adj=0, minminor=9, ortho=0)
for t in range(30):
    d = 19; psi = orth(cn(d, 1))[:, 0]; C = [ctx(d, 10, psi) for _ in range(3)]
    for (VX, sX), (VY, sY), (VW, sW) in itertools.permutations(C):
        e["ortho"] = max(e["ortho"], np.abs(VX.conj().T @ VX - np.eye(10)).max(), np.abs(VX @ sX - psi).max())
        Z = VX.conj().T @ VY - VX.conj().T @ VW @ VW.conj().T @ VY; sv = np.linalg.svd(Z, compute_uv=False)
        e["rank_gap"] = min(e["rank_gap"], sv[8]); e["s10"] = max(e["s10"], sv[9]); e["ker"] = max(e["ker"], np.abs(Z @ sY).max(), np.abs(Z.conj().T @ sX).max())
        cof = np.array([[(-1)**(i+j)*np.linalg.det(np.delete(np.delete(Z, i, 0), j, 1)) for j in range(10)] for i in range(10)])   # adj = cof^T
        al = np.vdot(np.outer(sX, sY), cof)/(sX @ sX)/(sY @ sY); e["adj"] = max(e["adj"], np.abs(cof - al*np.outer(sX, sY)).max()/abs(al)); e["minminor"] = min(e["minminor"], np.abs(cof/al).min())
print({k: "%.1e" % v for k, v in e.items()})
# remark "(a),(b) are equivalent to the vanishing of the last term of the global identity": test in d = 20
d = 20; psi = orth(cn(d, 1))[:, 0]; (VX, sX), (VY, sY), (VW, sW) = [ctx(d, 10, psi) for _ in range(3)]
Z = VX.conj().T @ (np.eye(d) - VW @ VW.conj().T) @ VY; sv = np.linalg.svd(Z, compute_uv=False); Q = orth(np.column_stack([VX, VW[:, :9]])); J = np.eye(d) - Q @ Q.conj().T
print("d = 20 generic: sigma_9 %.2e, sigma_10 %.1e, kernels %.1e, but last term of GLOBAL-ID |P_J V_Y| = %.3f (nonzero): (a),(b) do not imply that it vanishes"
      % (sv[8], sv[9], max(np.abs(Z @ sY).max(), np.abs(Z.conj().T @ sX).max()), np.linalg.norm(J @ VY)))

print("== ORDFORM on random triples (only psi in all three spans is needed)")
e1 = e2 = 0
for t in range(300):
    d = int(rng.integers(8, 24)); r = [int(rng.integers(2, d-1)) for _ in range(3)]; psi = orth(cn(d, 1))[:, 0]; (VX, sX), (VY, _), (VZ, _) = [ctx(d, q, psi) for q in r]
    PX, PY, PZ = [V @ V.conj().T for V in (VX, VY, VZ)]; E = PX + PY + PZ - 1.5*np.eye(d) - 1.5*np.outer(psi, psi.conj()); D = PY - PZ
    if r[0] < 3: continue
    nof = globals().get("nof", 0) + 1
    v = VX @ cn(r[0]); vp = VX @ cn(r[0]); v = v/np.linalg.norm(v); vp -= v*np.vdot(v, vp)
    v = v*np.exp(-1j*np.angle(np.vdot(psi, v))); vp = vp*np.exp(-1j*np.angle(np.vdot(psi, vp))); m, mp = np.vdot(psi, v).real, np.vdot(psi, vp).real
    w, wp = v - m*psi, vp - mp*psi; h, hp = E @ w, E @ wp
    e1 = max(e1, abs(np.vdot(v, PY @ PZ @ vp) - (9/8*m*mp + np.vdot(h, hp)/2 - (np.vdot(h, D @ wp) - np.vdot(D @ w, hp))/4)))
    e2 = max(e2, abs(np.vdot(w, D @ wp) - np.vdot(h, D @ wp) - np.vdot(D @ w, hp)))
print("ORDFORM samples used:", nof); print("formula %.1e, second formula %.1e" % (e1, e2))

print("== SIG")
e1 = e2 = e3 = 0; mnn = 9
for t in range(200):
    Q = [orth(cn(18, 9)) for _ in range(3)]; A, B, C = [q @ q.conj().T for q in Q]; S = B + C - np.eye(18); lam, U = np.linalg.eigh(S)
    if t % 2: A = U[:, lam < 0] @ U[:, lam < 0].conj().T                    # R_A = -sign(S): equality case
    kap = np.linalg.svd(Q[1].conj().T @ Q[2], compute_uv=False); sig = np.sum(kap*(1-kap)) - 2; E = A + B + C - 1.5*np.eye(18); RA = 2*A - np.eye(18); tE = np.trace(E @ E).real
    e1 = max(e1, abs(sig - (.25 - tE/2 + .5*(np.abs(lam).sum() + np.trace(S @ RA).real)))); gap = sig - .25 + tE/2; mnn = min(mnn, gap)
    if t % 2: e2 = max(e2, abs(gap)); e3 = max(e3, np.abs(E @ A - A @ E).max())
print("identity %.1e, min gap %.2e, equality case: gap %.1e, [E, A'] %.1e" % (e1, mnn, e2, e3))
# trace consequence (3/2) tr E^2 + tr E^3 = 3/4 is Sum f(f-3/2)^2 = (n-27)/4 with n = 30; check the general form 4 tr_W[(3/2+E)E^2] = n - 27 on realizations

L = base_realizations() + extra_realizations() + split_realizations(); H = h33(); EAC = edges_between(H, 0, 2)
for _ in range(5): L.append(blow(H, *EAC[int(rng.integers(len(EAC)))], .9*np.exp(1j*rng.normal())*rng.uniform(.2, 1), .9*np.exp(1j*rng.normal())*rng.uniform(.2, 1), ph=(np.exp(1j*rng.normal()), 1), name="cplx blow"))
f = dict(tr=0, far=9, farpairs=9, setA=9, setB=9, ord10=9, pint=0, pintmin=9, cov=9, nine_p=0, nine_K4=0, nine_x=0, nine_slack=0, normbound=9); nfar = nset = nord = n9 = 0
for R in L:
    fix_phases(R); err, tri = check_real(R); assert err < 1e-8 and tri == 0
    V = R.V; d = R.D; N = V.shape[1]; G = V.conj().T @ V; s = (V.conj().T @ R.psi).real; c = s**2; u = 1 - 9*c; adj = (np.abs(G) > 1e-9) & ~np.eye(N, dtype=bool)
    Pi = [V[:, J] @ V[:, J].conj().T for J in R.I]; P = np.outer(R.psi, R.psi.conj()); E = sum(Pi) - 1.5*np.eye(d) - 1.5*P
    pos = [len([x for x in J]) for J in R.I]; f["tr"] = max(f["tr"], abs(4*np.trace((1.5*np.eye(d) + E) @ E @ E).real - 4*0 - (N - 27)))
    dist3 = ~(adj | np.eye(N, dtype=bool) | ((adj.astype(int) @ adj.astype(int)) > 0))
    for x in range(N):
        for J in R.I:
            S = [y for y in J if dist3[x, y]]
            if S: m = c[S].sum(); nfar += 1; f["far"] = min(f["far"], u[x] - m); [f.__setitem__("farpairs", min(f["farpairs"], 1 - 9*c[x] - c[y], .2 - c[x] - c[y])) for y in S]
    for a, b in itertools.product(range(3), repeat=2):           # FAR(b), exhaustive over R (|R| <= 3), maximal S, one context with 10 events
        if len(R.I[a]) != 10 and len(R.I[b]) != 10: continue
        for r in (1, 2, 3):
            for T in itertools.combinations(R.I[a], r):
                S = [y for y in R.I[b] if all(dist3[x, y] for x in T)]
                if S: mR, mS = c[list(T)].sum(), c[S].sum(); nset += 1; f["setB"] = min(f["setB"], 1 - mR - mS - 8*mR*mS)
    for X, Y, Z in itertools.permutations(range(3)):             # ORDFORM set version for |X| = 10, exhaustive |R| <= 4 with maximal S
        if len(R.I[X]) != 10: continue
        I = R.I[X]; T = Pi[X] @ E @ E @ Pi[X]; f["normbound"] = min(f["normbound"], 1/4 - np.linalg.eigvalsh(T)[-1])
        pth = adj[np.ix_(I, R.I[Y])].astype(int) @ adj[np.ix_(R.I[Y], R.I[Z])].astype(int) @ adj[np.ix_(R.I[Z], I)].astype(int)
        for r in (1, 2, 3, 4):
            for A in itertools.combinations(range(10), r):
                S = [j for j in range(10) if j not in A and not pth[list(A), j].any()]
                if S: mR, mS = c[I[list(A)]].sum(), c[I[S]].sum(); nord += 1; f["ord10"] = min(f["ord10"], 1 - mR - mS - 8*mR*mS)
    for A, B in itertools.permutations(range(3), 2):
        J = R.I[B]; cb, sb = c[J], s[J]
        if cb.min() < 1e-13: continue
        X = V[:, J].conj().T @ Pi[A] @ V[:, J]; p = np.diag(X).real; M = adj[np.ix_(R.I[A], J)].astype(int); n = M.T @ M; off = ~np.eye(len(J), dtype=bool); w = np.outer(cb, cb)
        kap = np.linalg.svd(V[:, R.I[A]].conj().T @ (np.eye(d) - P) @ V[:, J], compute_uv=False); K4 = np.sum(kap**4); x = X/np.outer(sb, sb)
        last = np.sum((w*(np.abs(x-1)**2 + n - 1))[off & (n >= 1)]); f["pint"] = max(f["pint"], abs(np.sum((w*n)[off]) - (1 + np.sum(p**2) - 2*np.sum(cb*p) - K4 + last))); f["pintmin"] = min(f["pintmin"], last)
        Bp = Pi[B] - P; Bt = Bp @ Pi[A] @ Bp - Bp/4; f["cov"] = min(f["cov"], 16/9*(np.trace(Bt @ Bt).real - np.sum((p - .25 - .75*cb)**2)) - np.sum(w[off & (n == 0)]))
        if len(R.I[A]) == 9 and np.abs(u[R.I[A]]).max() < 1e-9:
            n9 += 1; f["nine_p"] = max(f["nine_p"], np.abs(p - 3*cb).max()); f["nine_K4"] = max(f["nine_K4"], abs(K4 - .5)); f["nine_x"] = max(f["nine_x"], np.abs((x - n)[off]).max())
            f["nine_slack"] = max(f["nine_slack"], abs(.5 - 6*np.sum(cb**2) - np.sum((w*n*(n-1))[off])))
print("== realizations:", len(L), " far (event, context) pairs", nfar, " far set pairs", nset, " ordered path-free set pairs (|X| = 10)", nord, " pairs with nine rigid events", n9)
for k, v in f.items(): print("   %-10s %.2e" % (k, v))
