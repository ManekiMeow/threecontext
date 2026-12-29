"""Checks for Theorem SC's ingredients (entry 8), on every (example, third context Z) with E|_W = 0:
 (TR)  tr(Pi_Z Pi_X Pi_Y) = 0 for all triples (triangle-freeness, all examples);
 (TL)  TRINE LEMMA: W in ker T, and for w in W: u = 2 Pi_X w, v = -2 Pi_Y w are unit, <u|v> = 1/2, u - v = w, Eu = Ev = 0;
 (TAIL) if Z has a one-line tail l (dim V = 1): |<l|g_a>|^2 = 1 - 9c_a for a in Z, and for X != Z with
        v1 = Pi_X l, v2 = 2 Pi_X E l, phi_x = <v2|g_x>, lam_a = <l|g_a>:
        edge formula <g_a|g_x> = 3 s_a s_x + conj(lam_a) phi_x on edges,
        (row') 3c_a(1-3f_X(a)) = |lam_a|^2 (<l|v2> - sum_{N_X(a)} |phi_x|^2),
        (col') 3c_x(1-3f_A(x)) = <v2|g_x><g_x|v1> - |phi_x|^2 sum_{N_A(x)} |lam_a|^2,
        (Gram) Pi_A Pi_X Pi_A = P + P_W/4 + nu_X l l^*,  nu_X = ||v1||^2."""
from lib import *
import numpy as np


def orth(M, tol=1e-9):
    U, s, _ = np.linalg.svd(M, full_matrices=False); return U[:, s > tol * max(1, s.max())]


def perp_in(Sb, Xb, tol=1e-9):
    M = Xb.conj().T @ Sb
    _, s, Vh = np.linalg.svd(M); r = int((s > tol).sum()); return Sb @ Vh[r:].conj().T


for R in all_examples():
    bases = [orth(R.V[:, I]) for I in R.I]; D = R.D; psi = R.psi.reshape(-1, 1); E = R.E; Adj = adjacency(R)
    tr = max(abs(np.trace(R.Pi[z] @ R.Pi[x] @ R.Pi[y])) for z in range(3) for x in range(3) for y in range(3)
             if len({x, y, z}) == 3)
    print("==", R.name, " (TR) max |tr Pi_Z Pi_X Pi_Y| = %.1e" % tr)
    s = np.array([np.vdot(R.V[:, i], R.psi) for i in range(R.n)])  # <g|psi> (complex in general)
    for z in range(3):
        x, y = [k for k in range(3) if k != z]
        parts = [M for M in (perp_in(bases[z], bases[x]), perp_in(bases[z], bases[y])) if M.shape[1]]
        V = orth(np.hstack(parts)) if parts else np.zeros((D, 0))
        W = perp_in(bases[z], np.hstack([V, psi]))
        if W.shape[1] == 0 or np.linalg.norm(E @ W) > 1e-8: continue
        T = R.Pi[x] + R.Pi[y] - 0.5 * np.eye(D)
        U = 2 * R.Pi[x] @ W; Vv = -2 * R.Pi[y] @ W
        tl = max(np.abs(T @ W).max(), np.abs(np.linalg.norm(U, axis=0) - 1).max(),
                 np.abs(np.linalg.norm(Vv, axis=0) - 1).max(),
                 np.abs(np.einsum('ij,ij->j', U.conj(), Vv) - 0.5).max(), np.abs(U - Vv - W).max(),
                 np.abs(E @ U).max(), np.abs(E @ Vv).max())
        msg = "   Z=%d dimW=%d dimV=%d (TL) max err %.1e" % (z, W.shape[1], V.shape[1], tl)
        if V.shape[1] == 1:
            l = V[:, 0]; Az = list(R.I[z]); lam = np.array([np.vdot(l, R.V[:, a]) for a in Az])
            e_tail = np.abs(np.abs(lam) ** 2 - (1 - 9 * R.c[Az])).max()
            errs = [e_tail]
            for X in (x, y):
                v1 = R.Pi[X] @ l; v2 = 2 * R.Pi[X] @ (E @ l); nu = np.vdot(v1, v1).real
                phi = {b: np.vdot(v2, R.V[:, b]) for b in R.I[X]}
                for i, a in enumerate(Az):
                    N = [b for b in R.I[X] if Adj[a, b]]
                    for b in N:  # edge formula (with complex <g|psi>)
                        errs.append(abs(np.vdot(R.V[:, a], R.V[:, b]) - 3 * s[a] * np.conj(s[b]) - np.conj(lam[i]) * phi[b]))
                    f = R.c[N].sum()
                    errs.append(abs(3 * R.c[a] * (1 - 3 * f) - abs(lam[i]) ** 2 * (np.vdot(l, v2) - sum(abs(phi[b]) ** 2 for b in N))))
                for b in R.I[X]:
                    N = [a for a in Az if Adj[a, b]]; f = R.c[N].sum()
                    rhs = np.vdot(v2, R.V[:, b]) * np.vdot(R.V[:, b], v1) - abs(phi[b]) ** 2 * sum(abs(lam[Az.index(a)]) ** 2 for a in N)
                    errs.append(abs(3 * R.c[b] * (1 - 3 * f) - rhs))
                PA = R.Pi[z]; G = PA @ R.Pi[X] @ PA - (psi @ psi.conj().T + W @ W.conj().T / 4 + nu * np.outer(l, l.conj()))
                errs.append(np.abs(G).max())
                msg += " | X=%d nu=%.4f <l|v2>=%.4f" % (X, nu, np.vdot(l, v2).real)
            msg += " | (TAIL) max err %.1e" % max(errs)
        print(msg)
