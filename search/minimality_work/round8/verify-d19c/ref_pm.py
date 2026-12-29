"""Referee (verify-d19c): independent check of the projection model D19C-PM, with a different construction of the
flat bases (a DFT matrix times random diagonal phases and a random unitary fixing the uniform vector) and KF19 checked
for ALL T (|T| = 0..9) in all six orderings, plus the exact analytic values."""
import os, itertools
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
rng = np.random.default_rng(2026)
d = 19; psi = np.zeros(d, complex); psi[0] = 1; P = np.outer(psi, psi.conj()); W = np.eye(d) - P
be = np.array([1, 0.]); ga = np.array([1/3, np.sqrt(8)/3]); al = (be - ga)/np.linalg.norm(be - ga)
def span(line):
    cols = [psi] + [np.concatenate([[0], np.kron(np.eye(9)[j], line)]).astype(complex) for j in range(9)]
    return np.column_stack(cols)
Qs = [span(al), span(be), span(ga)]
Pis = [q @ q.conj().T for q in Qs]; Xp = [p - P for p in Pis]
E = sum(Pis) - 1.5*np.eye(d) - 1.5*P
print("E psi = 0: %.1e ; E^2 = W/36: %.1e ; spectrum of E on W: %s" % (np.abs(E @ psi).max(), np.abs(E @ E - W/36).max(),
      np.unique(np.round(np.linalg.eigvalsh(E), 10))))
print("tr(A'B'C') = %.15f ; (3/2)trE^2 + trE^3 = %.15f" % (np.trace(Xp[0] @ Xp[1] @ Xp[2]).real,
      1.5*np.trace(E @ E).real + np.trace(E @ E @ E).real))
def flat(Q):
    F = np.exp(2j*np.pi*np.outer(np.arange(10), np.arange(10))/10)/np.sqrt(10)   # row 0 = uniform
    R = np.zeros((10, 10), complex); R[0, 0] = 1
    R[1:, 1:] = np.linalg.qr(rng.normal(size=(9, 9)) + 1j*rng.normal(size=(9, 9)))[0]
    C = R @ F                                     # unitary, row 0 (psi-coordinates) uniform of modulus 1/sqrt(10)
    C = C*np.exp(2j*np.pi*rng.random(10))[None, :]
    V = Q @ C
    ov = V.conj().T @ psi
    return V*(ov/np.abs(ov))[None, :]
def cosines(Y, Z):
    Y1 = np.linalg.svd(W @ Qs[Y])[0][:, :9]; Z1 = np.linalg.svd(W @ Qs[Z])[0][:, :9]
    return np.linalg.svd(Y1.conj().T @ Z1, compute_uv=False)
worst = dict(c=0, l11=0, kf=np.inf, cnt=0)
for trial in range(4):
    Vs = [flat(Q) for Q in Qs]
    for X in range(3):
        V = Vs[X]; s = (V.conj().T @ psi).real; c = s**2
        worst['c'] = max(worst['c'], np.abs(c - 0.1).max(), np.abs(V.conj().T @ V - np.eye(10)).max())
        u = 1 - 9*c
        worst['l11'] = max(worst['l11'], np.abs(np.linalg.norm(E @ V, axis=0)**2 - u/4).max())
        for Y, Z in [(t1, t2) for t1 in range(3) for t2 in range(3) if len({X, t1, t2}) == 3]:
            dev = np.sort((cosines(Y, Z) - 0.5)**2)
            for t in range(0, 10):
                for T in itertools.combinations(range(10), t):
                    T = list(T); nT = [y for y in range(10) if y not in T]
                    psiT = V[:, T] @ s[T] if t else np.zeros(d)
                    mT = c[T].sum() if t else 0.0
                    if mT >= 1 - 1e-12: continue
                    rhs = 0.25*u[nT].sum() - np.linalg.norm(E @ psiT)**2/(1 - mT)
                    worst['kf'] = min(worst['kf'], rhs - dev[:9 - t].sum()); worst['cnt'] += 1
print("flat bases: max |c - 1/10|, orthonormality err %.1e ; Lemma 1.1 err %.1e" % (worst['c'], worst['l11']))
print("KF19 (Prop 3.114(a)) all T, all orderings: %d cases, min slack %.2e (>= 0 up to rounding)" % (worst['cnt'], worst['kf']))
for (Y, Z) in [(1, 2), (0, 1), (0, 2)]:
    k = cosines(Y, Z); print("pair %d%d cosines: %s ; sigma = %.6f" % (Y, Z, np.round(np.unique(np.round(k, 8)), 6), np.sum(k*(1 - k)) - 2))
for X in range(3):
    print("rank of E on S_X (X = %d): %d" % (X, np.linalg.matrix_rank(E @ Pis[X], tol=1e-9)))
