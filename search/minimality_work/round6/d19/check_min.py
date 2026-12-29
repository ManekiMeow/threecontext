"""R6-MIN: every step of the lower bound for event probabilities in a 10-event context A (a removed; A9 = A \\ a; eps = 9c_a), tested on all 10-event contexts
of the test realizations and all a; then the scalar inequality for (10,10,10)."""
import os, sys
os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
idn = {}; ineq = {}
def I(k, v): idn[k] = max(idn.get(k, 0), abs(v))
def Q(k, v): ineq[k] = min(ineq.get(k, 9), v)
cases = 0
for R in base_realizations() + extra_realizations() + split_realizations():
    fix_phases(R); V = R.V; d = R.D; G = V.conj().T @ V; adj = np.abs(G) > 1e-9; s = (V.conj().T @ R.psi).real; c = s**2; psi = R.psi
    P = np.outer(psi, psi.conj()); E = sum(R.Pi) - 1.5*np.eye(d) - 1.5*P; u = 1 - 9*c
    for A in range(3):
        if len(R.I[A]) != 10 or c[R.I[A]].min() < 1e-9: continue
        Ks = [k for k in range(3) if k != A]; D = R.Pi[Ks[0]] - R.Pi[Ks[1]]
        for a in R.I[A]:
            cases += 1; A9 = np.array([x for x in R.I[A] if x != a]); W = V[:, A9]; P9 = W @ W.conj().T; ca = c[a]; ep = 9*ca
            I("sum u = 9c_a", u[A9].sum() - ep)
            e = lambda x: np.vdot(V[:, x], E @ V[:, x]).real
            t9 = np.trace(P9 @ E).real; E9 = P9 @ E @ P9; D9 = P9 @ D @ P9; trT = 0; F = []; S1 = 0; Rs = 0; cr = 0; zs = []
            f = {K: np.array([c[[b for b in R.I[K] if adj[x, b]]].sum() for x in A9]) for K in Ks}
            for K in Ks:
                KI = np.array(R.I[K]); T2 = np.trace(P9 @ R.Pi[K] @ P9 @ R.Pi[K]).real; trT += T2
                p = np.array([np.linalg.norm(P9 @ V[:, b])**2 for b in KI]); cb = c[KI]; kb = adj[np.ix_(A9, KI)].sum(0); fb = adj[np.ix_(A9, KI)].T @ c[A9]
                Q("S1 integrality", T2 + np.sum(f[K]**2) - 2*(1-ca) - np.sum((p-cb)**2 + cb**2*(kb-1)))
                eb = np.array([sum(abs(np.vdot(V[:, x], E @ V[:, b]))**2 for x in A9 if adj[x, b]) for b in KI])
                r = 4*eb - 6*s[a]*s[KI]*G[a, KI].real*adj[a, KI]; y = 9*cb*fb
                I("S4 p_b formula", np.abs(p - (6*cb - y + r)).max()); I("S4 sum r", r.sum() - 4*eb.sum() + 6*ca); Q("S4 k_b >= 9 f", (kb - 9*fb).min())
                zeta = y.sum() - 3; I("S4 zeta", zeta - (9*np.sum(c[A9]*f[K]) - 3)); n = len(KI)
                rhs = (1.5 - zeta + r.sum())**2/n + 15/(4*n) + np.sum(cb*r)
                Q("S4 convexity", np.sum((p-cb)**2 + cb**2*(kb-1)) - rhs); pa = np.linalg.norm(R.Pi[K] @ V[:, a])**2
                Q("S4 sum c_b r_b", np.sum(cb*r) + ca/3 + s[a]*np.sqrt(pa)/3); F.append(pa)
            I("p_B(a)+p_C(a)", sum(F) - (0.5 + 1.5*ca + e(a)))
            I("S2 trace identity", trT - (9/8 + .75*(1-ca) + 9/8*(1-ca)**2 + t9/2 + 1.5*ca*e(a) + np.trace(E9@E9).real/2 + np.trace(D9@D9).real/2))
            Q("S2 trE9^2 <= eps/4", ep/4 - np.trace(E9@E9).real); Q("S2 trD9^2 <= eps", ep - np.trace(D9@D9).real)
            g = f[Ks[0]] + f[Ks[1]]; dd = f[Ks[0]] - f[Ks[1]]; gam = g - 2/3; ua = u[A9]; ea = np.array([e(x) for x in A9])
            Q("S3 d^2 <= u g", (ua*g - dd**2).min()); Q("S3 gamma upper", ((-ea + ua/2)/(9*c[A9]) - gam).min()); Q("S3 gamma^2", (ua*g*(1-g)/(9*c[A9]) - gam**2).min())
            Q("|e| bound", (np.sqrt(ua.clip(0)*(1-c[A9]))/2 - np.abs(ea)).min())
print("cases (context, removed event):", cases)
print("identities:", {k: "%.1e" % v for k, v in idn.items()}); print("inequalities, min slack:", {k: "%.2e" % v for k, v in ineq.items()})
# scalar inequality (R6-MIN): a realization needs need(eps, n) >= 0, eps = 9c_a, both other contexts with <= n events; every term is increasing in eps
def need(ep, n=10):
    from mpmath import mp, mpf, sqrt
    mp.dps = 40; ep = mpf(ep); lam = mpf(3)/n; k = mpf(2)/3 + lam; c = ep/9
    return (sqrt((8+ep)*ep)/2*(k/(1-ep) - mpf(1)/2) + k/2*ep/(1-ep)          # t9/2 + (2/3+lam) Gamma
        + (mpf(5)/8 + mpf(1)/3)*ep + mpf(7)/4*c + mpf(9)/8*c**2                # trace terms, sum u g / 2
        + ep/(8*(1-ep)) + abs(mpf(1)/2-lam)*ep*sqrt(ep/(1-ep))/2               # gamma^2, u gamma
        + lam*mpf(2)/3*ep                                                      # -lam (2/3) eps from Z, + lam 12 c from R_B + R_C
        + mpf(2)/3*c + sqrt(2)*sqrt(c)*sqrt(1+ep/6)/3                          # - sum_K sum_b c_b r_b
        - (mpf(12)/n - 1))
if __name__ == "__main__":
    for n, N in ((10, 300), (11, 900)):
        lo, hi = 0.0, 0.3
        for _ in range(60):
            m = (lo+hi)/2; lo, hi = (m, hi) if need(m, n) < 0 else (lo, m)
        from fractions import Fraction
        from mpmath import mpf
        print("other contexts <= %d events: need < 0 for eps < %.6f (c < 1/%.1f); need at c = 1/%d: %s" % (n, lo, 9/lo, N, need(mpf(9)/N, n)))
