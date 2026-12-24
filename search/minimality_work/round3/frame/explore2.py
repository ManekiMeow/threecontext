"""Operators on S_A for a 10-event context A: X = Pi_A Pi_Y Pi_Z Pi_A, M_Y, M_Z, K_Z = X M_Z^-1, L_Z = 2K_Z + 1,
leakage space H_Z = Pi_A Pi_Y Q_Z (Q_Z = S_Z cap S_A^perp).  Check theta_z = K_Z eta_z + h_z, h_z in H_Z, and
Gamma_N (K_Z eta_z + h_z) = 0.  Work in the orthonormal basis (g_a) of S_A (coordinates C^10)."""
from flib import *
np.set_printoptions(precision=4, suppress=True, linewidth=170)

def analyse(R, a, Y, Z, verbose=True):
    Adj, G = adjacency(R)
    I = R.I[a]; VA = R.V[:, I]               # columns g_a
    co = lambda M: VA.conj().T @ M @ VA      # operator on C^d -> matrix in A-basis
    MY, MZ = co(R.Pi[Y]), co(R.Pi[Z])
    X = co(R.Pi[Y] @ R.Pi[Z])
    s = np.real(VA.conj().T @ R.psi)
    KZ = X @ np.linalg.inv(MZ); KY = X.conj().T @ np.linalg.inv(MY)
    LZ = 2 * KZ + np.eye(10); LY = 2 * KY + np.eye(10)
    # Z-sector relative to A: S_Z cap S_A^perp
    VZ = R.V[:, R.I[Z]]; Mz = VA.conj().T @ VZ            # 10 x |Z|
    w, U = np.linalg.eigh(Mz.conj().T @ Mz); QZ = VZ @ U[:, w < 1e-9]   # basis of Q_Z (in C^d)
    HZ = co(R.Pi[Y]) @ np.zeros((10, 0)) if QZ.shape[1] == 0 else VA.conj().T @ R.Pi[Y] @ QZ
    out = dict(MY=MY, MZ=MZ, X=X, KZ=KZ, KY=KY, LZ=LZ, LY=LY, s=s, HZ=HZ)
    if verbose:
        print("  |Y| = %d, |Z| = %d, dim Q_Z = %d, rank H_Z = %d" % (len(R.I[Y]), len(R.I[Z]), QZ.shape[1],
              np.linalg.matrix_rank(HZ, 1e-9) if HZ.shape[1] else 0))
        print("  diag X max %.1e ; X psi - psi %.1e ; ||X - X^*|| = %.4f" % (np.abs(np.diag(X)).max(),
              np.linalg.norm(X @ s - s), np.linalg.norm(X - X.conj().T)))
        print("  K_Z hermitian? ||K_Z - K_Z^*|| = %.4f ; spectrum of K_Z:" % np.linalg.norm(KZ - KZ.conj().T), np.sort_complex(np.linalg.eigvals(KZ)))
        print("  L_Z spectrum:", np.sort_complex(np.linalg.eigvals(LZ)))
        H = (LZ + LZ.conj().T) / 2
        print("  Herm part of L_Z spectrum:", np.linalg.eigvalsh(H), " ||L_Z - 3P||_HS^2 = %.4f" % np.linalg.norm(LZ - 3 * np.outer(s, s)) ** 2)
    # per-event check
    err = 0; errl = 0
    for j, z in enumerate(R.I[Z]):
        gz = R.V[:, z]; eta = VA.conj().T @ gz; theta = VA.conj().T @ R.Pi[Y] @ gz
        h = theta - KZ @ eta
        N = np.where(Adj[I, z])[0]
        err = max(err, np.abs(h[N] + (KZ @ eta)[N]).max())
        if HZ.shape[1]:
            P = HZ @ np.linalg.pinv(HZ); errl = max(errl, np.linalg.norm(h - P @ h))
        else:
            errl = max(errl, np.linalg.norm(h))
    if verbose: print("  max |Gamma_N theta| = %.1e ; max dist(h_z, H_Z) = %.1e" % (err, errl))
    return out

if __name__ == "__main__":
    for nm in ["10_11_29", "point-C", "point-B"]:
        R = load(nm)
        a = [k for k in range(3) if len(R.I[k]) == 10][0]
        for Y in range(3):
            for Z in range(3):
                if len({a, Y, Z}) < 3: continue
                print("==", nm, "A=%d Y=%d Z=%d" % (a, Y, Z))
                try:
                    analyse(R, a, Y, Z)
                except np.linalg.LinAlgError as e:
                    print("  singular:", e)
