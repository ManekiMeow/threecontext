"""Check the shape-(i) row/column/Gram formulas on realizations whose span is
psi + (8 common trines) + tail T (H33 blow-ups are of this type, with an A-line l).
For a 10-event context A with tail line l, and another context X:
  v1 = P_{X_T} l,  v2 = 2 P_{X_T} E l,  phi_x = <v2|g_x>,  h_x = <g_x|l>,  lam_a = <l|g_a>
  column: 3c_x(1-3f_A(x)) = <g_x|v2><v1|g_x> - |<v2|g_x>|^2 Gamma_N,  Gamma_N = sum_{a in N_A(x)} |lam_a|^2
  row:    3c_a(1-3f_X(a)) = |lam_a|^2 (nu_X - sum_{x in N_X(a)} |phi_x|^2),  nu_X = ||v1||^2
  Gram:   (G G*)_{aa'} = d/4 + (3/4) s_a s_a' + (nu_X - 1/4) conj(lam_a) lam_a'
"""
import sys, os
os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search')
import numpy as np
from pair_intersection import h33, blowup, certified

def tail_check(R, Aidx):
    D = R.D; E = R.E
    # trine part: eigenvalue 3/2 of F on psi^perp; tail = rest of psi^perp
    F = sum(R.Pi); w, U = np.linalg.eigh(F)
    W = np.eye(D) - R.P
    tri = U[:, np.abs(w - 1.5) < 1e-7]
    T = U[:, (np.abs(w - 1.5) > 1e-7) & (np.abs(w - 3) > 1e-7)]
    PT = T @ T.conj().T
    print("  dim trine part %d, dim tail %d" % (tri.shape[1], T.shape[1]))
    PiA = R.Pi[Aidx]
    At = PT @ PiA @ PT; wa, Ua = np.linalg.eigh(At); l = Ua[:, -1]
    print("  rank of A on tail: %d" % (wa > 0.5).sum())
    I = R.I; V = R.V; c = R.c; s = np.sqrt(c)
    G = V.conj().T @ V
    lam = np.array([np.vdot(l, V[:, a]) for a in I[Aidx]])
    for X in range(3):
        if X == Aidx: continue
        XT = PT @ R.Pi[X] @ PT
        v1 = XT @ l; v2 = 2 * XT @ E @ l; nu = np.vdot(v1, v1).real
        GA = G[np.ix_(I[Aidx], I[X])]
        adj = np.abs(GA) > 1e-9
        phi = np.array([np.vdot(v2, V[:, x]) for x in I[X]])
        errc = 0; errr = 0
        for j, x in enumerate(I[X]):
            N = np.where(adj[:, j])[0]
            f = c[I[Aidx]][N].sum(); Gam = (np.abs(lam[N]) ** 2).sum()
            lhs = 3 * c[x] * (1 - 3 * f)
            rhs = np.vdot(V[:, x], v2) * np.vdot(v1, V[:, x]) - abs(phi[j]) ** 2 * Gam
            errc = max(errc, abs(lhs - rhs))
        for i, a in enumerate(I[Aidx]):
            N = np.where(adj[i, :])[0]
            f = c[I[X]][N].sum()
            lhs = 3 * c[a] * (1 - 3 * f); rhs = abs(lam[i]) ** 2 * (nu - (np.abs(phi[N]) ** 2).sum())
            errr = max(errr, abs(lhs - rhs))
        sA = s[I[Aidx]]
        GG = GA @ GA.conj().T
        pred = np.eye(len(sA)) / 4 + 0.75 * np.outer(sA, sA) + (nu - 0.25) * np.outer(lam.conj(), lam)
        # edge formula
        erre = 0
        for i, a in enumerate(I[Aidx]):
            for j, x in enumerate(I[X]):
                if adj[i, j]:
                    erre = max(erre, abs(GA[i, j] - (3 * s[a] * s[x] + np.conj(lam[i]) * phi[j])))
        print("  X = %d-event context: nu_X = %.4f, |v2 - v1| = %.2e, ||v2||^2 = %.4f; column err %.1e, row err %.1e, Gram err %.1e, edge err %.1e"
              % (len(I[X]), nu, np.linalg.norm(v2 - v1), np.vdot(v2, v2).real, errc, errr, np.abs(GG - pred).max(), erre))

for which in ["point-C", "point-B"]:
    R = blowup(which); print(R.name)
    A = [k for k in range(3) if len(R.I[k]) == 10][0]
    tail_check(R, A)
