# Sample "valid" d=19 subspace triples (three 9-dim subspaces A',B',C' of C^18 with Re tr(A'B'C') = -1, which is
# equivalent to the three context budgets tr(k'E^2) = 1/4) by perturbing the all-trine configuration, and test whether
# the degree-1 obstruction operator D_AB = A'QA' - A'B'QB'A' (Q = 1/4 - E^2) is positive definite on A'.
import os; os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
rng = np.random.default_rng(1)
n = 18
def proj(Bm):
    Q, _ = np.linalg.qr(Bm); return Q @ Q.conj().T
# all-trine: nine blocks, lines at 0, 60, 120 degrees
def trine():
    A = np.zeros((n, 9)); B = np.zeros((n, 9)); C = np.zeros((n, 9))
    for j in range(9):
        for M, th in ((A, 0.0), (B, np.pi/3), (C, 2*np.pi/3)):
            M[2*j, j] = np.cos(th); M[2*j+1, j] = np.sin(th)
    return A, B, C
def herm(X): return (X + X.conj().T)/2
def randU(eps, cplx):
    X = rng.normal(size=(n, n)) + (1j*rng.normal(size=(n, n)) if cplx else 0)
    X = (X - X.conj().T)/2
    w, V = np.linalg.eigh(1j*X) if cplx else np.linalg.eigh(1j*X)
    return V @ np.diag(np.exp(-1j*eps*w)) @ V.conj().T
A0, B0, C0 = trine()
stats = []; neg = 0; tot = 0
for trial in range(400):
    cplx = trial % 2 == 1
    G = [rng.normal(size=(n, n)) + (1j*rng.normal(size=(n, n)) if cplx else 0) for _ in range(3)]
    G = [(X - X.conj().T)/2 for X in G]
    def config(t):
        Ps = []
        for M0, X in zip((A0, B0, C0), G):
            w, V = np.linalg.eigh(1j*X)
            U = V @ np.diag(np.exp(-1j*t*w)) @ V.conj().T
            Ps.append(proj(U @ M0))
        return Ps
    def f(t):
        Ap, Bp, Cp = config(t); return np.trace(Ap @ Bp @ Cp).real + 1.0
    # find t with f(t) = 0 by bisection on [0, tmax] (f(0) = -1/8 < 0)
    lo, hi = 0.0, 0.05
    while f(hi) < 0 and hi < 3: hi *= 1.6
    if f(hi) < 0: continue
    for _ in range(50):
        mid = (lo + hi)/2
        if f(mid) < 0: lo = mid
        else: hi = mid
    Ap, Bp, Cp = config(hi)
    E = Ap + Bp + Cp - 1.5*np.eye(n)
    Q = 0.25*np.eye(n) - E @ E
    for (X, Y) in ((Ap, Bp), (Bp, Cp), (Cp, Ap), (Ap, Cp), (Bp, Ap), (Cp, Bp)):
        w, U = np.linalg.eigh(X); U = U[:, w > 0.5]
        Dm = U.conj().T @ (X @ Q @ X - X @ Y @ Q @ Y @ X) @ U
        ev = np.linalg.eigvalsh(herm(Dm))
        lam = np.linalg.eigvalsh(herm(U.conj().T @ E @ E @ U)).max()
        stats.append((ev.min(), lam, hi)); tot += 1
        if ev.min() < -1e-10: neg += 1
stats = np.array(stats)
print("samples:", tot, " D_AB not PD:", neg)
print("min eig D over samples: %.4f ; lambda_max(A'E^2A') range [%.3f, %.3f]; t range [%.3f,%.3f]"
      % (stats[:,0].min(), stats[:,1].min(), stats[:,1].max(), stats[:,2].min(), stats[:,2].max()))
idx = np.argsort(stats[:,0])[:5]
print("worst cases (minEigD, lam_max, t):", stats[idx])
