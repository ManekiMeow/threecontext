"""S18 boundary check (point-C: A=0,Y=1,Z=2; point-B: A=0,Y=2,Z=1; and complex/degenerate variants with a 10-context 0):
X = Pi_A Pi_Y Pi_Z Pi_A vs P - Q (Q = (C - C^2)/2, C = cosine operator of (S_A, S_Y)), Q_aa = c_a,
Re X_ab >= 0 and the POS identity <w|Q|w> = 2 s_a s_b Re X_ab; zeros of X only where w lies in ker Q."""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations

def orth(V):
    U, s, Wh = np.linalg.svd(V, full_matrices=False); return U[:, s > 1e-10]

def run(R, ka, ky, kz):
    G = R.V.conj().T @ R.V
    IA, IY, IZ = R.I[ka], R.I[ky], R.I[kz]
    VA = R.V[:, IA]; s = (VA.conj().T @ R.psi)
    assert np.abs(s.imag).max() < 1e-12 and s.real.min() > 0
    s = s.real
    QY = orth(R.V[:, IY]); QZ = orth(R.V[:, IZ])
    PY = QY @ QY.conj().T; PZ = QZ @ QZ.conj().T
    MY = VA.conj().T @ PY @ VA
    P = np.outer(s, s)
    # cosine operator: C = sqrt(MY - P) restricted (MY = P + C^2 on S_A in the aligned calculus)
    w_, U_ = np.linalg.eigh(MY - P); w_ = np.clip(w_, 0, None)
    C = U_ @ np.diag(np.sqrt(w_)) @ U_.conj().T
    Q = (C - C @ C) / 2
    X = VA.conj().T @ PY @ PZ @ VA
    c = s ** 2
    errX = np.abs(X - (P - Q)).max(); errQ = np.abs(np.diag(Q).real - c).max()
    minRe = min(X[i, j].real for i in range(10) for j in range(10) if i != j)
    zeros = [(i, j) for i in range(10) for j in range(i + 1, 10) if abs(X[i, j]) < 1e-9]
    # POS identity
    errpos = 0.0
    for i in range(10):
        for j in range(10):
            if i == j: continue
            w = np.zeros(10, dtype=complex); w[i] = s[j]; w[j] = -s[i]
            errpos = max(errpos, abs((w.conj() @ Q @ w).real - 2 * s[i] * s[j] * X[i, j].real))
    kerQ = [(i, j) for (i, j) in zeros]
    return errX, errQ, minRe, len(zeros), errpos, np.sort(np.linalg.eigvalsh(C))[:3]

if __name__ == "__main__":
    Rs = base_realizations() + extra_realizations() + split_realizations()
    for R in Rs:
        for ka in range(3):
            if len(R.I[ka]) != 10: continue
            for ky in range(3):
                if ky == ka: continue
                kz = 3 - ka - ky
                errX, errQ, minRe, nz, errpos, ev = run(R, ka, ky, kz)
                print("%-42s A=%d Y=%d Z=%d |X-(P-Q)|=%.1e |Q_aa-c_a|=%.1e min Re X_ab=%.2e #zero pairs=%d POS-id err=%.1e" % (
                    R.name[:42], ka, ky, kz, errX, errQ, minRe, nz, errpos))
