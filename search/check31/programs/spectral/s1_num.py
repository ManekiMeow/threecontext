"""Random numerical test of the comparison inequalities used in S1 (no trace condition is needed for them) and of the trace identities.
Ranks 9,9,10 in dimension D = 19..28, real and complex, generic and strongly correlated subspaces."""
import numpy as np
rng = np.random.default_rng(3)
def proj(X): q, _ = np.linalg.qr(X); return q@q.conj().T
worst = dict(u1=9., v4=9., v2=9., rule=9.); idm = 0.; cnt = 0
for it in range(6000):
    D = int(rng.integers(19, 29)); cx = it % 2
    def G(n, k): return rng.normal(size=(n, k))+(1j*rng.normal(size=(n, k)) if cx else 0)
    XA, XB, XC = G(D, 9), G(D, 9), G(D, 10); m = it % 6
    if m == 1: k = int(rng.integers(1, 9)); XB[:, :k] = XA[:, :k]+.05*XB[:, :k]
    if m == 2: k = int(rng.integers(1, 9)); XC[:, :k] = -XA[:, :k]-XB[:, :k]+.1*XC[:, :k]
    if m == 3: XC[:, :9] = XB+rng.uniform(0, .5)*XC[:, :9]
    if m == 4: s = rng.uniform(0, .3); XB = XA@G(9, 9)+s*XB; XC[:, :9] = XA+s*XC[:, :9]
    if m == 5:   # eight trine planes, shared lines, small perturbation
        XA = np.zeros((D, 9), complex if cx else float); XB = XA.copy(); XC = np.zeros((D, 10), XA.dtype)
        for i in range(8):
            for X, th in ((XA, 0), (XB, 2*np.pi/3), (XC, 4*np.pi/3)): X[2*i, i] = np.cos(th); X[2*i+1, i] = np.sin(th)
        XA[16, 8] = 1; XC[16, 8] = 1; XB[17, 8] = 1; XC[17, 9] = 1; e = 10.**rng.uniform(-4, 0)
        XA = XA+e*G(D, 9); XB = XB+e*G(D, 9); XC = XC+e*G(D, 10)
    A, B, C = map(proj, (XA, XB, XC)); F = A+B+C; s = np.linalg.eigvalsh(2*F-3*np.eye(D))
    kept = s[D-19:]; disc = s[:D-19]; e = float((3+disc).sum()); u = np.sort(np.maximum(-kept, 0))[::-1]; v = np.sort(np.maximum(kept, 0))[::-1]
    worst["u1"] = min(worst["u1"], u[0]-1); worst["v4"] = min(worst["v4"], u[:4].sum()-1-v[0]); worst["v2"] = min(worst["v2"], v[0]+v[1]-(u[0]-1-e))
    x = u[0]; y = u[1]; worst["rule"] = min(worst["rule"], v[:4].sum()-(x+y-2-e))
    tau = np.trace(A@B@C).real; Qf = 6+2*np.trace(A@B+B@C+C@A).real
    idm = max(idm, abs((s**2*(3+s)).sum()-8-48*(tau+1)), abs((s**2).sum()-(4*Qf-248+9*D)), abs(s.sum()-(56-3*D)))
    # reflected planes and principal planes, general trace tau
    I = np.eye(D); R = 2*C-I; X = I-C; P = R@B@R; nrm = lambda M: np.linalg.norm(M)**2
    d2 = nrm(A@(I+2*C)@B)
    idm = max(idm, abs(d2-(np.trace(A@B)+4*tau+4*np.trace(A@C@B@C)).real), abs(nrm(X@(A-P))-(18-2*np.trace(A@B).real-np.trace(C@(A+B)).real+6*tau-4*np.trace(A@C@B@C).real)),
              abs(nrm(A-P)-2*(9-nrm(A@R@B))), abs(9-nrm(A@R@B)-(9-(d2-8*tau))))
    cnt += 1
print("samples", cnt, "minimal slack:", {k: float(f"{v:.3e}") for k, v in worst.items()}, "largest identity error", f"{idm:.1e}")
