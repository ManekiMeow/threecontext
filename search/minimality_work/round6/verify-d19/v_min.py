"""Referee check of R6-MIN, own implementation.  (A) every identity / inequality of steps 1-5 on 10-event contexts, including the sharp family
"split of a point of H33 with a tiny twin" ((10,12,12), c_a -> 0), where both sides of the final inequality tend to 0 = 12/12 - 1.
(B) aggregated inequality (1)+(steps 2-4) with the actual e_x, gamma, r_b (no estimates), then the chain of estimates one by one.
(C) scalar inequality in interval arithmetic."""
import os, sys, warnings; warnings.filterwarnings("ignore")
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases, split, blow, blowup, h33, certified, edges_between, check_real
mn = {}; mx = {}
def ge(k, v): v = float(v); mn[k] = min(mn.get(k, 1e9), v)
def eq(k, v): v = float(np.max(np.abs(v))); mx[k] = max(mx.get(k, 0), v)

def rhs_scalar(ep, n):
    lam = 3/n; k = 2/3 + lam; c = ep/9
    return (np.sqrt((8+ep)*ep)/2*(k/(1-ep) - .5) + k/2*ep/(1-ep) + 23/24*ep + 7/4*c + 9/8*c*c + ep/(8*(1-ep)) + abs(.5-lam)*ep*np.sqrt(ep/(1-ep))/2
            + 2/3*lam*ep + 2/3*c + np.sqrt(2)/3*np.sqrt(c)*np.sqrt(1+ep/6))

def check(R, A, a):
    V = R.V; d = R.D; psi = R.psi; I = np.eye(d); s = (V.conj().T @ psi).real; c = s**2; G = V.conj().T @ V; adj = (np.abs(G) > 1e-9) & ~np.eye(V.shape[1], dtype=bool)
    Pi = [V[:, J] @ V[:, J].conj().T for J in R.I]; P = np.outer(psi, psi.conj()); E = sum(Pi) - 1.5*I - 1.5*P
    A9 = [x for x in R.I[A] if x != a]; u = 1 - 9*c; eps = 9*c[a]; ca = c[a]
    P9 = V[:, A9] @ V[:, A9].conj().T; psi9 = P9 @ psi; Ks = [k for k in range(3) if k != A]; nK = [len(R.I[k]) for k in Ks]; n = max(nK); lam = 3/n; k_ = 2/3 + lam
    eq("sum_A9 u = 9c", u[A9].sum() - eps); eq("|psi9|^2", np.vdot(psi9, psi9).real - (1-ca))
    ex = {x: np.vdot(V[:, x], E @ V[:, x]).real for x in R.I[A]}; t = sum(ex[x] for x in A9); eq("t = tr P9E", t - np.trace(P9 @ E).real)
    D = Pi[Ks[0]] - Pi[Ks[1]]; E9 = P9 @ E @ P9; D9 = P9 @ D @ P9
    eq("P9 D P9 = P9(ED+DE)P9", D9 - P9 @ (E @ D + D @ E) @ P9); eq("<psi9|E|psi9> = c e_a", np.vdot(psi9, E @ psi9) - ca*ex[a])
    trE = np.trace(E9 @ E9).real; trD = np.trace(D9 @ D9).real; ge("eps/4 - tr E9^2", eps/4 - trE); ge("eps - tr D9^2", eps - trD)
    tot1L = 0; tot1R = 0; bsum = 0; rsum = 0; crsum = 0; zsum = 0; trT = 0; fsum = 0; low4 = 0; f = {}
    for K, m in zip(Ks, nK):
        J = R.I[K]; X = V[:, J].conj().T @ P9 @ V[:, J]; N = adj[np.ix_(A9, J)].astype(int); nbb = N.T @ N; cb = c[J]; sb = s[J]; off = ~np.eye(m, dtype=bool)
        T = P9 @ Pi[K] @ P9; T2 = np.trace(T @ T).real; eq("tr T^2 = sum |X|^2", T2 - np.sum(np.abs(X)**2)); trT += T2
        f[K] = N @ cb; F2 = np.sum(f[K]**2); fsum += F2; eq("sum n cc' = sum f^2", np.sum(nbb*np.outer(cb, cb)) - F2)
        eq("X = 0 without common neighbour", X[off & (nbb == 0)] if (off & (nbb == 0)).any() else 0)
        integ = np.sum(((np.abs(X - np.outer(sb, sb))**2 + (nbb-1)*np.outer(cb, cb))*(nbb >= 1))[off]); ge("integrality sum", integ)
        p = np.diag(X).real; kb = np.diag(nbb); br = np.sum((p-cb)**2 + cb**2*(kb-1)); bsum += br
        eq("(1) exact: trT^2+sum f^2-2(1-c)-br = integ", T2 + F2 - 2*(1-ca) - br - integ)
        Fb = N.T @ c[A9]; Z = V[:, A9].conj().T @ E @ V[:, J]; r = 4*np.sum(np.abs(Z)**2*N, axis=0) - 6*s[a]*sb*G[a, J].real; y = 9*cb*Fb
        eq("p_b = 6c - y + r", p - (6*cb - y + r)); ge("k_b - 9F_b", (kb - 9*Fb).min()); q = y - r
        ge("per event: bracket - completed square", ((p-cb)**2 + cb**2*(kb-1) - ((q-4.5*cb)**2 + 15/4*cb**2 + cb*r)).min())
        zeta = 9*np.sum(c[A9]*f[K]) - 3; RK = r.sum(); eq("sum q = 3+zeta-R", q.sum() - (3+zeta-RK)); ge("R_K + 6c", RK + 6*ca)
        ge("sum_b bracket - CS bound", br - (((1.5-zeta+RK)**2 + 15/4)/m + np.sum(cb*r))); ge("... linearised with n = max", br - ((6-3*(zeta-RK))/n + np.sum(cb*r)))
        pa = np.linalg.norm(Pi[K] @ V[:, a])**2; ge("sum c_b r_b bound", np.sum(cb*r) + ca/3 + s[a]*np.sqrt(pa)/3); low4 += pa; rsum += RK; crsum += np.sum(cb*r); zsum += zeta
    eq("trace identity step 2", trT - (9/8 + .75*(1-ca) + 9/8*(1-ca)**2 + t/2 + 1.5*ca*ex[a] + trE/2 + trD/2))
    ge("step 2 bound", 3 - 3*ca + 9/8*ca**2 + t/2 + .75*ca + 5/8*eps - trT); eq("p_B(a)+p_C(a)", low4 - (.5 + 1.5*ca + ex[a]))
    g = f[Ks[0]] + f[Ks[1]]; dd = f[Ks[0]] - f[Ks[1]]; gam = g - 2/3; ux = u[A9]; e9 = np.array([ex[x] for x in A9]); cx = c[A9]; Gam = gam.sum()
    for i, x in enumerate(A9):
        Nx = [b for K in Ks for b in R.I[K] if adj[x, b]]; W = V[:, Nx]; eq("N(x) orthonormal", W.conj().T @ W - np.eye(len(Nx))); h = E @ V[:, x]; ph = np.linalg.norm(W.conj().T @ h)**2
        eq("gam formula", gam[i] + 2/(9*cx[i])*(e9[i]/2 + ux[i]/4 - 2*ph)); eq("|h|^2 = u/4", np.vdot(h, h).real - ux[i]/4)
    ge("gam^2 bound", ((ux/(9*cx))*g*(1-g) - gam**2).min()); ge("d^2 <= u g", (ux*g - dd**2).min()); ge("gam upper", ((-e9 + ux/2)/(1-ux) - gam).min()); ge("g <= 1", (1-g).min())
    ge("|e_x| bound", (np.sqrt(np.clip(ux, 0, None)*(1-cx))/2 - np.abs(e9)).min()); ge("sum |e| bound", np.sqrt((8+eps)*eps)/2 - np.abs(e9).sum())
    ge("sum f^2 bound", 2 + 2/3*Gam + .5*np.sum(gam**2) + eps/3 + .5*np.sum(ux*gam) - fsum); eq("zeta_B+zeta_C", zsum - (Gam - 2/3*eps - np.sum(ux*gam)))
    # aggregated: exact gam, e, with estimates of steps 2-4
    agg = t/2 + k_*Gam + 23/24*eps + 7/4*ca + 9/8*ca**2 + .5*np.sum(gam**2) + (.5-lam)*np.sum(ux*gam) + 2/3*lam*eps + 2/3*ca + np.sqrt(2)/3*np.sqrt(ca)*np.sqrt(1+eps/6) - (12/n - 1)
    ge("aggregated inequality (step 5, actual t, Gam)", agg); (ge("t/2+k Gam bound (eps < 1, i.e. a not rigid)", np.abs(e9).sum()*(k_/(1-eps) - .5) + k_/2*eps/(1-eps) - t/2 - k_*Gam) if eps < 1 - 1e-6 else None)
    ge("final scalar inequality", rhs_scalar(eps, n) - (12/n - 1)); return n, eps, agg, rhs_scalar(eps, n) - (12/n - 1)

if __name__ == "__main__":
    H = h33(); L = base_realizations() + extra_realizations() + split_realizations()
    pc = blowup("point-C")
    for al in (0.3, 0.6, 0.9, 0.99, 0.999, 0.99999): L.append(split(H, H.I[0][3], al, name="split H33 point, a=%g" % al))
    E_AC = edges_between(H, 0, 2); E_AB = edges_between(H, 0, 1); rng = np.random.default_rng(1)
    for _ in range(6):
        (u, v) = E_AC[int(rng.integers(len(E_AC)))]; z = rng.normal(size=4); al = 0.9*np.exp(1j*z[0])*rng.uniform(.2, 1); ga = 0.9*np.exp(1j*z[1])*rng.uniform(.2, 1)
        L.append(blow(H, u, v, al, ga, ph=(np.exp(1j*z[2]), np.exp(1j*z[3])), name="complex blow-up"))
    for (al, ga) in ((.999, .999), (.999, .5), (.5, .999), (.9999, .01)): L.append(blow(H, *E_AC[7], al, ga, name="near-degenerate blow-up"))
    c1 = certified("10_11_29"); E12 = edges_between(c1, 1, 2); L.append(blow(c1, *E12[5], .8+.1j, .3-.2j, name="complex blow-up of (10,11,29)")); L.append(split(c1, c1.I[1][2], .4, name="split B of (10,11,29)"))
    cases = 0
    for R in L:
        fix_phases(R); err, tri = check_real(R); assert err < 1e-8 and tri == 0, (R.name, err, tri)
        for A in range(3):
            if len(R.I[A]) != 10 or R.c[R.I[A]].min() < 1e-13: continue
            c = np.abs(R.V.conj().T @ R.psi)**2; best = min(R.I[A], key=lambda x: c[x])
            for a in R.I[A]:
                out = check(R, A, a); cases += 1
                if a == best: print("%-40s |others| <= %2d  smallest c = %.2e  aggregated slack %.4f  scalar slack %.4f" % (R.name[:40], out[0], c[a], out[2], out[3]))
    print("cases", cases); print("identities (max error):"); [print("   %-45s %.1e" % kv) for kv in mx.items()]; print("inequalities (min slack):"); [print("   %-45s %.2e" % kv) for kv in mn.items()]
    from mpmath import iv, mpf
    iv.dps = 40
    def riv(c, n):
        c = iv.mpf(c[0])/iv.mpf(c[1]); ep = 9*c; lam = iv.mpf(3)/n; k = iv.mpf(2)/3 + lam; half = iv.mpf(1)/2; lm = half - lam if n >= 6 else lam - half
        return (iv.sqrt((8+ep)*ep)/2*(k/(1-ep) - half) + k/2*ep/(1-ep) + iv.mpf(23)/24*ep + iv.mpf(7)/4*c + iv.mpf(9)/8*c*c + ep/(8*(1-ep))
                + lm*ep*iv.sqrt(ep/(1-ep))/2 + iv.mpf(2)/3*lam*ep + iv.mpf(2)/3*c + iv.sqrt(2)/3*iv.sqrt(c)*iv.sqrt(1+ep/6)) - (iv.mpf(12)/n - 1)
    for c, n in (((1, 326), 10), ((1, 325), 10), ((1, 1050), 11), ((1, 1043), 11), ((1, 1042), 11)): print("interval: c = %d/%d, n = %d: RHS - (12/n-1) in %s" % (c[0], c[1], n, riv(c, n)))
