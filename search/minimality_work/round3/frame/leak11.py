"""(10,11,29), A = ctx 0, Z = B (11 events, one Z-sector direction q): t_z = <q|g_z>, and the per-z singularity defect
 of the compression of K_Z to span N_A(z)."""
from flib import *
np.set_printoptions(precision=4, suppress=True, linewidth=160)
R = load("10_11_29"); Adj, G = adjacency(R)
A, Y, Z = 0, 2, 1
I = R.I[A]; VA = R.V[:, I]
VZ = R.V[:, R.I[Z]]; M = VA.conj().T @ VZ
w, U = np.linalg.eigh(M.conj().T @ M); q = VZ @ U[:, w < 1e-9]; q = q[:, 0]
X = VA.conj().T @ R.Pi[Y] @ R.Pi[Z] @ VA; MZ = VA.conj().T @ R.Pi[Z] @ VA; K = X @ np.linalg.inv(MZ)
h = VA.conj().T @ R.Pi[Y] @ q
print("||h|| =", np.linalg.norm(h))
for z in R.I[Z]:
    N = np.where(Adj[I, z])[0]; eta = VA.conj().T @ R.V[:, z]
    t = np.vdot(q, R.V[:, z])
    KN = K[np.ix_(N, N)]
    sv = np.linalg.svd(KN, compute_uv=False)
    print(" z=%d |N|=%d t_z=%+.4f  smallest singular value of K_N = %.4f  |Gamma_N(K eta + t h)| = %.1e" % (
        z, len(N), np.real(t), sv[-1], np.abs((K @ eta + t * h)[N]).max()))
