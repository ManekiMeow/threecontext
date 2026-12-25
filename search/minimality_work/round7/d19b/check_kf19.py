"""KF19 check on the projection model of exclusions/03 (nine identical real line triples, all c = 1/10, E = +-1/6 on W;
Lemma 1.1 holds there, so the full chain tr(P_U'E^2) = 2c_x/(1-c_x) >= Lambda_8 can be tested; equality expected),
for random orthonormal event bases of the three 10-dim spans with all <g|psi> = 1/sqrt(10), and for subsets T."""
import os, itertools
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from check_deg1 import blocks

def proj_model():
    # lines in R^2: beta at angle 0, gamma with <beta|gamma> = 1/3, alpha parallel to beta - gamma
    b = np.array([1.0, 0.0]); g = np.array([1/3, np.sqrt(8)/3]); a = b - g; a /= np.linalg.norm(a)
    d = 19; psi = np.zeros(d); psi[0] = 1
    Q = []
    for line in (a, b, g):
        cols = [psi]
        for j in range(9):
            v = np.zeros(d); v[1 + 2*j:3 + 2*j] = line; cols.append(v)
        Q.append(np.column_stack(cols))
    return psi, Q

def flat_basis(Qk, psi, rng):
    """orthonormal basis of span(Qk) with all overlaps <g|psi> = 1/sqrt(10): first vector of a unitary whose first
    column is the uniform vector, applied to (psi, e_1..e_9)."""
    n = Qk.shape[1]
    H = rng.standard_normal((n, n)); H[:, 0] = 1.0
    U, _ = np.linalg.qr(H)              # first column = +-uniform
    U = U * np.sign(U[0, 0])
    # coordinates: row 0 = psi-coefficient; want g_i = sum_r U[r, i]... use rows as events
    M = U.T                              # rows orthonormal; column 0 = uniform 1/sqrt(n)
    return Qk @ M                        # columns g_i = Qk @ M[:, i], <psi|g_i> = M[0, i] = 1/sqrt(10)

rng = np.random.default_rng(3)
psi, Q = proj_model(); d = 19; P = np.outer(psi, psi)
Pis = [q @ q.T for q in Q]; E = sum(Pis) - 1.5*np.eye(d) - 1.5*P
print("E^2 = 1/36 on W:", np.abs(E @ E - (np.eye(d) - P)/36).max())
worst_eq = 0; worst_T = np.inf; gapKF = {0: [], 1: [], 2: []}
for trial in range(5):
    V = [flat_basis(Q[k], psi, rng) for k in range(3)]
    for X in range(3):
        Y, Z = [k for k in range(3) if k != X]
        k_, p_, m_ = blocks(V[Y], V[Z], psi)
        dev = np.sort((k_ - 0.5)**2)
        VX = V[X]; c = (VX.T @ psi)**2
        Ap = Pis[X] - P
        for x in range(10):
            w = VX[:, x] - np.sqrt(c[x])*psi; w /= np.linalg.norm(w)
            PU = Ap - np.outer(w, w)
            tr = np.trace(PU @ E @ E)
            worst_eq = max(worst_eq, abs(tr - 2*c[x]/(1-c[x]))); gapKF[X].append(tr - dev[:8].sum())
        for T in itertools.combinations(range(10), 3):
            T = list(T); sT = VX[:, T] @ np.sqrt(c[T]); mT = c[T].sum()
            notT = [x for x in range(10) if x not in T]
            rhs = 0.25*sum(1 - 9*c[x] for x in notT) - np.linalg.norm(E @ sT)**2/(1 - mT)
            worst_T = min(worst_T, rhs - dev[:6].sum())
print("KF19 |T|=1 in the projection model: max |tr(P_U'E^2) - 2c/(1-c)| = %.2e" % worst_eq)
for X in range(3):
    print("   X = %d: tr(P_U'E^2) - Lambda_8(YZ) in [%.3e, %.3e]  (>= 0; = 0 for X = 0, whose partner pair has all cosines 1/3)" % (X, min(gapKF[X]), max(gapKF[X])))
print("KF19 |T|=3: min [(1/4)sum_{not T} u - |E psi_T|^2/(1-m(T)) - Lambda_6] = %.3e (must be >= 0)" % worst_T)
