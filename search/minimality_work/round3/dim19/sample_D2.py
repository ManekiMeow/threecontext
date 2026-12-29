# As sample_D.py but with LOW-RANK perturbation generators (concentrated E), to reach lambda_max(A'E^2A') near 1/4.
import os; os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
rng = np.random.default_rng(7)
n = 18
def proj(Bm):
    Q, _ = np.linalg.qr(Bm); return Q @ Q.conj().T
def trine():
    A = np.zeros((n, 9)); B = np.zeros((n, 9)); C = np.zeros((n, 9))
    for j in range(9):
        for M, th in ((A, 0.0), (B, np.pi/3), (C, 2*np.pi/3)):
            M[2*j, j] = np.cos(th); M[2*j+1, j] = np.sin(th)
    return A, B, C
def herm(X): return (X + X.conj().T)/2
A0, B0, C0 = trine()
res = []
for trial in range(600):
    cplx = trial % 2 == 1
    r = [1, 2, 3, 4, 6][trial % 5]
    G = []
    for _ in range(3):
        L = rng.normal(size=(n, r)) + (1j*rng.normal(size=(n, r)) if cplx else 0)
        R = rng.normal(size=(n, r)) + (1j*rng.normal(size=(n, r)) if cplx else 0)
        X = L @ R.conj().T; G.append((X - X.conj().T)/2 * rng.uniform(0, 1))
    def config(t):
        Ps = []
        for M0, X in zip((A0, B0, C0), G):
            w, V = np.linalg.eigh(1j*X)
            U = V @ np.diag(np.exp(-1j*t*w)) @ V.conj().T
            Ps.append(proj(U @ M0))
        return Ps
    def f(t):
        Ap, Bp, Cp = config(t); return np.trace(Ap @ Bp @ Cp).real + 1.0
    lo, hi = 0.0, 0.02
    while f(hi) < 0 and hi < 20: hi *= 1.5
    if f(hi) < 0: continue
    for _ in range(50):
        mid = (lo + hi)/2
        if f(mid) < 0: lo = mid
        else: hi = mid
    Ap, Bp, Cp = config(hi)
    # require pairwise complementarity (no intersections) -- check smallest singular values of [X Y] bases
    E = Ap + Bp + Cp - 1.5*np.eye(n)
    Q = 0.25*np.eye(n) - E @ E
    for (X, Y) in ((Ap, Bp), (Bp, Cp), (Cp, Ap), (Ap, Cp), (Bp, Ap), (Cp, Bp)):
        w, U = np.linalg.eigh(X); U = U[:, w > 0.5]
        w2, U2 = np.linalg.eigh(Y); U2 = U2[:, w2 > 0.5]
        kap = np.linalg.svd(U.conj().T @ U2, compute_uv=False)
        Dm = U.conj().T @ (X @ Q @ X - X @ Y @ Q @ Y @ X) @ U
        ev = np.linalg.eigvalsh(herm(Dm))
        lam = np.linalg.eigvalsh(herm(U.conj().T @ E @ E @ U)).max()
        res.append((ev.min(), lam, kap.max(), kap.min(), r))
res = np.array(res)
print("samples", len(res), " not PD:", (res[:,0] < -1e-10).sum())
print("lambda_max range [%.3f, %.3f]" % (res[:,1].min(), res[:,1].max()))
for lamlo in (0.1, 0.15, 0.2, 0.23):
    sel = res[res[:,1] > lamlo]
    if len(sel): print("lam>%.2f: n=%d, min eig D %.4f, frac not PD %.3f" % (lamlo, len(sel), sel[:,0].min(), (sel[:,0] < -1e-10).mean()))
idx = np.argsort(res[:,0])[:6]
print("worst (minEigD, lam_max, kmax, kmin, rank):\n", res[idx])
