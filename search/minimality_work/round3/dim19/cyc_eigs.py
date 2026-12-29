# For each context X with |X| events, the cyclic product X_A = V_A^* Pi_B Pi_C V_A (= O_AB O_BC O_CA).
# Claims to test: s_A is a left and right eigenvector (eigenvalue 1); the other |A|-1 eigenvalues zeta
# lie in the numerical range of B'C', so Re zeta >= -1/8, and sum zeta = -1 (zero diagonal).
# For |A| = 10: Re zeta in [-1/8, 0]; for a real realization det X_A <= 0.
from lib import *
np.set_printoptions(precision=4, suppress=True, linewidth=170)
for R in all_reals():
    G, adj = info(R)
    print("==", R.name, " real?", np.abs(R.V.imag).max() < 1e-12)
    for k in range(3):
        l, m = [t for t in range(3) if t != k]
        VA = R.V[:, R.I[k]]
        X = VA.conj().T @ R.Pi[l] @ R.Pi[m] @ VA
        s = np.sqrt(R.c[R.I[k]])
        ev = np.linalg.eigvals(X)
        i1 = np.argmin(np.abs(ev - 1)); rest = np.delete(ev, i1)
        print("  ctx %d (|A|=%d): |diag| max %.1e, |Xs-s| %.1e, |X^T s - s| %.1e, sum rest %.6f, min Re %.5f, max Re %.5f, det %.3e"
              % (k, len(R.I[k]), np.abs(np.diag(X)).max(), np.linalg.norm(X @ s - s), np.linalg.norm(X.conj().T @ s - s),
                 rest.sum().real, rest.real.min(), rest.real.max(), np.linalg.det(X).real))
        if len(R.I[k]) == 10:
            print("     rest eigenvalues:", np.sort_complex(rest))
