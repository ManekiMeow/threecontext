"""d19c entry 1: the projection model of exclusions/03 satisfies every ingredient of idea (1) (aggregated KF19 for
|T| <= 2 in all three contexts, Lemma 3.73(d), Prop 3.100(d), sigma >= 0, Lemma 1.1, tr(A'B'C') = -1, moment identity)
while r_X = 9 for every context and no principal cosine equals 1/2.  So no certificate built from these ingredients
can bound r_X or force a half-cosine.  Random flat event bases (all c = 1/10), real and complex."""
import os, sys, itertools
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np

def proj_model():
    b = np.array([1.0, 0.0]); g = np.array([1/3, np.sqrt(8)/3]); a = b - g; a /= np.linalg.norm(a)
    d = 19; psi = np.zeros(d, dtype=complex); psi[0] = 1
    Q = []
    for line in (a, b, g):
        cols = [psi]
        for j in range(9):
            v = np.zeros(d, dtype=complex); v[1 + 2*j:3 + 2*j] = line; cols.append(v)
        Q.append(np.column_stack(cols))
    return psi, Q

def flat_basis(Qk, rng, cplx):
    n = Qk.shape[1]
    H = rng.standard_normal((n, n)) + (1j*rng.standard_normal((n, n)) if cplx else 0); H[:, 0] = 1.0
    U, _ = np.linalg.qr(H)
    U = U / (U[0, 0] / abs(U[0, 0]))       # first column = +uniform
    M = U.T                                 # column i: coefficients of g_i; M[0, i] = 1/sqrt(10)
    V = Qk @ M
    ov = V.conj().T @ Qk[:, 0]
    return V * (ov / np.abs(ov))[None, :]   # rephase: <g|psi> = 1/sqrt(10) > 0

def blocks(QY, QZ, psi):
    d = len(psi); W = np.eye(d) - np.outer(psi, psi.conj())
    Y1 = np.linalg.svd(W @ QY)[0][:, :9]; Z1 = np.linalg.svd(W @ QZ)[0][:, :9]
    U, s, Vh = np.linalg.svd(Y1.conj().T @ Z1)
    u = Y1 @ U; v = Z1 @ Vh.conj().T
    return s, (u + v)/np.sqrt(2*(1 + s)), (u - v)/np.sqrt(2*(1 - s))

psi, Q = proj_model(); d = 19; P = np.outer(psi, psi.conj()); Wp = np.eye(d) - P
Pis = [q @ q.conj().T for q in Q]; Xp = [Pi - P for Pi in Pis]
E = sum(Pis) - 1.5*np.eye(d) - 1.5*P
ev = np.linalg.eigvalsh((E + E.conj().T)/2)
print("E^2 - W/36:", np.abs(E @ E - Wp/36).max(), " tr E:", abs(np.trace(E)),
      " moment (3/2)trE^2 + trE^3 - 3/4:", abs(1.5*np.trace(E @ E) + np.trace(E @ E @ E) - 0.75))
for X in range(3):
    # rank of E on X' (= rank of E Pi_X), eigenvalues of E restricted
    sv = np.linalg.svd(E @ Xp[X], compute_uv=False)
    print("context %d: rank(E on X') = %d (smallest nonzero sv %.4f)" % (X, int((sv > 1e-9).sum()), sv[8]))
print("tr(A'B'C') =", np.trace(Xp[0] @ Xp[1] @ Xp[2]).real, " tr(A'C'B') =", np.trace(Xp[0] @ Xp[2] @ Xp[1]).real)
names = "ABC"; sig = {}
for (Y, Z) in [(1, 2), (0, 1), (0, 2)]:
    k, p, m = blocks(Q[Y], Q[Z], psi)
    sig[(Y, Z)] = np.sum(k*(1 - k)) - 2
    print("pair %s%s: cosines %s ; min |k - 1/2| = %.4f ; sigma = %.4f" % (names[Y], names[Z], np.round(np.sort(k), 6),
          np.abs(k - 0.5).min(), sig[(Y, Z)]))
# Prop 3.100(d): sigma_BC = 1/4 - tr(E^2)/2 + (tr|S| + tr(S R_A))/2 on W
worst = {"L11": 0, "KF": np.inf, "blk": 0, "d100": 0, "id_T": 0}
rng = np.random.default_rng(11)
for trial in range(6):
    cplx = trial % 2 == 1
    V = [flat_basis(Q[k], rng, cplx) for k in range(3)]
    for X in range(3):
        Y, Z = [t for t in range(3) if t != X]
        k, p, m = blocks(Q[Y], Q[Z], psi)
        dev = np.sort((k - 0.5)**2)
        VX = V[X]; s = (VX.conj().T @ psi).real; c = s**2; u = 1 - 9*c
        for x in range(10):
            g = VX[:, x]
            worst["L11"] = max(worst["L11"], abs(np.linalg.norm(E @ g)**2 - u[x]/4))
            blk = np.sum((2*k + 1)**2*np.abs(p.conj().T @ g)**2 + (2*k - 1)**2*np.abs(m.conj().T @ g)**2)
            worst["blk"] = max(worst["blk"], abs(blk - u[x]))
        for t in (0, 1, 2):
            for T in itertools.combinations(range(10), t):
                T = list(T); notT = [y for y in range(10) if y not in T]
                sT = VX[:, T] @ s[T] if t else np.zeros(d); mT = c[T].sum() if t else 0.0
                rhs = 0.25*u[notT].sum() - np.linalg.norm(E @ sT)**2/(1 - mT)
                # exact identity: tr(P_{U'_T} E^2) = rhs, U'_T = span{g_y: y not in T} minus C psi_{X-T}
                B = VX[:, notT]; psiN = B @ s[notT]; PU = B @ B.conj().T - np.outer(psiN, psiN.conj())/np.vdot(psiN, psiN).real
                worst["id_T"] = max(worst["id_T"], abs(np.trace(PU @ E @ E).real - rhs))
                worst["KF"] = min(worst["KF"], rhs - dev[:9 - t].sum())
    # Prop 3.100(d) for the three pairs
    for X in range(3):
        Y, Z = [t for t in range(3) if t != X]
        Sop = Wp @ (Xp[Y] + Xp[Z] - Wp) @ Wp; RX = 2*Xp[X] - Wp
        w, U = np.linalg.eigh((Sop + Sop.conj().T)/2)
        w = w[np.abs(w) > 1e-9]
        rhs = 0.25 - np.trace(E @ E).real/2 + (np.abs(w).sum() + np.trace(Sop @ RX).real)/2
        worst["d100"] = max(worst["d100"], abs(rhs - sig[(Y, Z) if (Y, Z) in sig else (Z, Y)]))
print("Lemma 1.1 per event: max err %.1e ; Lemma 3.73(d) block identity: max err %.1e" % (worst["L11"], worst["blk"]))
print("KF19 identity tr(P_U'_T E^2) = RHS for |T| <= 2: max err %.1e ; KF19 slack min over |T| <= 2: %.3e (>= 0)" %
      (worst["id_T"], worst["KF"]))
print("Prop 3.100(d) identity: max err %.1e ; sigma >= 0 for all pairs: %s" % (worst["d100"], all(v > -1e-12 for v in sig.values())))
