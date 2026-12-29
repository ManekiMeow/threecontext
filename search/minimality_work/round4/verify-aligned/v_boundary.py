"""Adversarial check at the two boundaries (genuine realizations): which consequences survive, and is every failure
explained by the boundary degeneracy?  For A = the 10-context and each Y:
 * six minimal cross-degrees;  * (S1) for Z-events: containments N_A(z) < N_A(z') and whether C_N is positive definite;
 * (P1): ordered pairs (a,b) with N_Z(b) <= N_Z(a) or N_Y(a) <= N_Y(b), and |Q^{1/2} w| there (must be 0);
 * (P2): pairs of A with no common neighbour in Y nor Z;  * level sets s_N^T C_N^{-1} s_N for Z-neighbourhoods."""
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations

def orth(V, tol=1e-10):
    U, s, Wh = np.linalg.svd(V, full_matrices=False); return U[:, s > tol]

def nbr(adj, x, I): return frozenset(y for y in I if adj[x, y])

def run(R, ka, ky, kz):
    G = R.V.conj().T @ R.V; adj = np.abs(G) > 1e-9
    psi = R.psi; IA, IY, IZ = R.I[ka], R.I[ky], R.I[kz]; VA = R.V[:, IA]
    Wp = np.eye(R.D) - np.outer(psi, psi.conj())
    Ap = orth(Wp @ VA); Yp = orth(Wp @ R.V[:, IY])
    U, kap, Vh = np.linalg.svd(Ap.conj().T @ Yp)
    kap = np.concatenate([kap, np.zeros(9 - len(kap))])
    ua = VA.conj().T @ (Ap @ U)
    s = np.real(VA.conj().T @ psi)
    C = ua @ np.diag(kap) @ ua.conj().T; Qm = ua @ np.diag(kap * (1 - kap) / 2) @ ua.conj().T
    degs = dict(AY=min(len(nbr(adj, a, IY)) for a in IA), AZ=min(len(nbr(adj, a, IZ)) for a in IA),
                YA=min(len(nbr(adj, y, IA)) for y in IY), ZA=min(len(nbr(adj, z, IA)) for z in IZ),
                YZ=min(len(nbr(adj, y, IZ)) for y in IY), ZY=min(len(nbr(adj, z, IY)) for z in IZ))
    # (S1) for Z
    NZ = {z: nbr(adj, z, IA) for z in IZ}
    idx = {a: i for i, a in enumerate(IA)}
    s1 = []; lev = []
    for z in IZ:
        N = sorted(idx[a] for a in NZ[z]); CN = C[np.ix_(N, N)]
        ev = np.linalg.eigvalsh(CN).min()
        lev.append((ev, float(np.real(s[N] @ np.linalg.solve(CN, s[N]))) if ev > 1e-9 else None))
        for z2 in IZ:
            if z2 != z and NZ[z] < NZ[z2]:
                N2 = sorted(idx[a] for a in NZ[z2]); s1.append((len(NZ[z]), len(NZ[z2]), np.linalg.eigvalsh(C[np.ix_(N2, N2)]).min()))
    # (P1)
    p1 = []
    for a in IA:
        for b in IA:
            if a == b: continue
            if nbr(adj, b, IZ) <= nbr(adj, a, IZ) or nbr(adj, a, IY) <= nbr(adj, b, IY):
                i, k = idx[a], idx[b]; w = np.zeros(10, complex); w[i] = s[k]; w[k] = -s[i]
                p1.append(np.sqrt(abs(np.vdot(w, Qm @ w))))
    p2 = sum(1 for i, a in enumerate(IA) for b in IA[i + 1:] if not (nbr(adj, a, IY) & nbr(adj, b, IY)) and not (nbr(adj, a, IZ) & nbr(adj, b, IZ)))
    levok = [l for (ev, l) in lev if l is not None]
    return np.round(np.sort(kap)[[0, -1]], 3), degs, s1, p1, p2, len(levok), (max(abs(np.array(levok) - 1)) if levok else None), sum(1 for (ev, l) in lev if l is None)

if __name__ == "__main__":
    Rs = base_realizations() + extra_realizations() + split_realizations()
    for R in Rs:
        for ka in range(3):
            if len(R.I[ka]) != 10: continue
            for ky in range(3):
                if ky == ka: continue
                kz = 3 - ka - ky
                kp, degs, s1, p1, p2, nl, el, nsing = run(R, ka, ky, kz)
                print("%-34s A%dY%dZ%d kap[min,max]=%s degs=%s | S1 containments %s | P1 dominated pairs %d, max |Q^1/2 w| %.1e | P2 doubly-unc %d | level sets ok %d (max err %s), C_N singular %d" % (
                    R.name[:34], ka, ky, kz, kp, degs, s1, len(p1), max(p1) if p1 else 0, p2, nl, ("%.0e" % el) if el is not None else None, nsing))
