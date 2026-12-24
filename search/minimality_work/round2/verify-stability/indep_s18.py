# Independent re-derivation (referee) of the S18 identities on the blow-ups; does not use the agent's lib.py.
import os, sys, itertools
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, '/home/user/threecontext/search')
import numpy as np
from pair_intersection import h33, blowup, certified

def orth(M, tol=1e-9):
    U, s, Vh = np.linalg.svd(M, full_matrices=False); return U[:, s > tol * max(1, s.max())]

def analyse(R, a, y, z, name):
    V = R.V; psi = R.psi; D = R.D; I = np.eye(D)
    A, Y, Z = list(R.I[a]), list(R.I[y]), list(R.I[z])
    s = np.real(V.conj().T @ psi); assert np.all(np.abs(np.imag(V.conj().T @ psi)) < 1e-12)
    c = s ** 2
    P = np.outer(psi, psi.conj())
    PA = V[:, A] @ V[:, A].conj().T; PY = V[:, Y] @ V[:, Y].conj().T; PZ = V[:, Z] @ V[:, Z].conj().T
    Ap = orth(PA - P); Yp = orth(PY - P)
    W, kap, Xh = np.linalg.svd(Ap.conj().T @ Yp)
    print("==", name, "| sizes", len(A), len(Y), len(Z), "| cosines", np.round(kap, 6))
    blocks = [j for j in range(len(kap)) if 1e-7 < kap[j] < 1 - 1e-7]
    capn = sum(kap > 1 - 1e-7)
    u = Ap @ W; v = Yp @ Xh.conj().T
    sec = [j for j in range(Ap.shape[1]) if j >= len(kap) or kap[j] <= 1e-7]
    print("   blocks", len(blocks), "cap dim", capn, "A-sector dim", len(sec))
    if not (len(blocks) == 8 and capn == 0 and len(sec) == 1):
        print("   not S18"); return
    q = u[:, sec[0]]
    print("   |Pi_Y q| =", np.linalg.norm(PY @ q), " <q|psi> =", abs(np.vdot(q, psi)))
    kk = kap[blocks]
    p = np.array([(u[:, j] + v[:, j]) / np.linalg.norm(u[:, j] + v[:, j]) for j in blocks]).T
    m = np.array([(u[:, j] - v[:, j]) / np.linalg.norm(u[:, j] - v[:, j]) for j in blocks]).T
    print("   max|kappa-1/2| %.1e  max|Pi_Z m - m| %.1e  max|Pi_Z p| %.1e" % (
        np.abs(kk - .5).max(), np.abs(PZ @ m - m).max(), np.abs(PZ @ p).max()))
    T = np.hstack([p, m]); PT = T @ T.conj().T; PR = I - P - PT
    for nm, Pk in [("A", PA), ("Y", PY), ("Z", PZ)]:
        print("   %s reduced by psi,T,R: %.1e" % (nm, max(np.abs(Pk @ PT - PT @ Pk).max(), np.abs(Pk @ P - P @ Pk).max())))
    E = R.E
    print("   |E on psi+T| = %.1e" % np.abs(E @ (P + PT)).max())
    uu = 1 - 9 * c
    print("   max | ||P_R g||^2 - u | over all events: %.1e" % max(abs(np.linalg.norm(PR @ V[:, x]) ** 2 - uu[x]) for x in range(R.n)))
    al = q.conj() @ V[:, A]; r = PZ @ q; t = np.real(np.vdot(q, r))
    print("   t = %.12f ; |alpha|^2-u: %.1e ; sum s alpha = %.1e" % (t, np.abs(np.abs(al) ** 2 - uu[A]).max(), abs((s[A] * al).sum())))
    print("   E g_a - alpha_a(r-q/2): %.1e" % max(np.linalg.norm(E @ V[:, A[i]] - al[i] * (r - q / 2)) for i in range(10)))
    th = r.conj() @ V[:, Y]; be = q.conj() @ V[:, Z]
    G = V.conj().T @ V; adj = np.abs(G) > 1e-9
    eY = max(abs(G[A[i], Y[j]] - (3 * s[A[i]] * s[Y[j]] + 2 * np.conj(al[i]) * th[j])) for i in range(10) for j in range(len(Y)) if adj[A[i], Y[j]])
    eZ = max(abs(G[A[i], Z[j]] - (3 * s[A[i]] * s[Z[j]] + np.conj(al[i]) * be[j])) for i in range(10) for j in range(len(Z)) if adj[A[i], Z[j]])
    print("   edge formula errs A-Y %.1e A-Z %.1e ; sum|theta|^2 = %.3e <= t(1-t) = %.3e" % (eY, eZ, (np.abs(th) ** 2).sum(), t * (1 - t)))
    yv = np.vstack([3 * s[A], al])  # columns y_a
    print("   frame err %.1e" % np.abs(yv @ yv.conj().T - np.diag([9, 1])).max())
    # neighbourhood equations
    worst = 0; NZs = []
    for j, zz in enumerate(Z):
        N = [i for i in range(10) if adj[A[i], zz]]; NZs.append(len(N))
        L = yv[:, N] @ yv[:, N].conj().T; w = np.array([s[zz], be[j]])
        worst = max(worst, np.abs(L @ w - np.array([3 * s[zz], be[j]])).max())
        M = L - np.diag([3, 1]); ev = np.linalg.eigvalsh(M)
        worst = max(worst, abs(np.trace(M) - (len(N) - 4)), min(abs(ev)))
    NYs = []
    for j, yy in enumerate(Y):
        N = [i for i in range(10) if adj[A[i], yy]]; NYs.append(len(N))
        L = yv[:, N] @ yv[:, N].conj().T; w = np.array([s[yy], 2 * th[j]])
        worst = max(worst, np.abs(L @ w - np.array([3 * s[yy], 0])).max())
    print("   nbhd eq worst %.1e ; |N_A(z)| %s ; |N_A(y)| %s" % (worst, sorted(NZs), sorted(NYs)))
    # Pi_A Pi_Z Pi_A formula and G_t form
    PU = u[:, blocks] @ u[:, blocks].conj().T
    print("   Pi_A Pi_Z Pi_A - (P + P_U/4 + t qq*) = %.1e" % np.abs(PA @ PZ @ PA - (P + PU / 4 + t * np.outer(q, q.conj()))).max())
    Gt = np.diag([1 / 3, 4 * t - 1])
    eG = max(abs(V[:, A[i]].conj() @ PZ @ V[:, A[k]] - 0.25 * yv[:, i].conj() @ Gt @ yv[:, k]) for i in range(10) for k in range(10) if i != k)
    print("   <a|Pi_Z|b> - y_a* G_t y_b /4 err %.1e" % eG)
    # Bloch deficiency vectors
    def bloch(y):
        return np.array([2 * np.real(np.conj(y[0]) * y[1]), 2 * np.imag(np.conj(y[0]) * y[1]), abs(y[0]) ** 2 - abs(y[1]) ** 2])
    zh = np.array([0, 0, 1.]); d = [zh - bloch(yv[:, i]) for i in range(10)]
    print("   sphere err %.1e, |d|^2-4u err %.1e, sum d - 2z err %.1e, sum_pairs d.d = %.1e, min d.d = %.4f" % (
        max(abs(np.linalg.norm(x - zh) - 1) for x in d), max(abs(d[i] @ d[i] - 4 * uu[A[i]]) for i in range(10)),
        np.linalg.norm(sum(d) - 2 * zh), sum(d[i] @ d[k] for i, k in itertools.combinations(range(10), 2)),
        min(d[i] @ d[k] for i, k in itertools.combinations(range(10), 2))))
    # uncovered pairs
    unc = [(i, k) for i, k in itertools.combinations(range(10), 2) if not any(adj[A[i], zz] and adj[A[k], zz] for zz in Z)]
    print("   uncovered A-pairs by Z:", unc, "; rigid events:", [i for i in range(10) if uu[A[i]] < 1e-12])
    # Y identity / m_Y(a)
    mY = [sum(c[yy] for yy in Y if adj[A[i], yy]) for i in range(10)]
    nu = [sum(abs(th[j]) ** 2 for j, yy in enumerate(Y) if adj[A[i], yy]) for i in range(10)]
    tan2 = [uu[A[i]] / (9 * c[A[i]]) for i in range(10)]
    print("   m_Y(a) - 1/3 - 4 nu tan^2: %.1e" % max(abs(mY[i] - 1 / 3 - 4 * nu[i] * tan2[i]) for i in range(10)))
    lhs = sum(c[yy] * (NYs[j] - 4) for j, yy in enumerate(Y)); rhs = 4 * sum(tan2[i] * nu[i] for i in range(10)) - 2 / 3
    print("   Y-identity: %.12f vs %.12f" % (lhs, rhs))
    # dim(S_A cap S_Z) vs t
    capAZ = 10 + len(Z) - np.linalg.matrix_rank(V[:, A + Z], tol=1e-8)
    print("   dim(S_A cap S_Z) =", capAZ, " t =", t)

for nm, (a, y, z) in [("point-C", (0, 1, 2)), ("point-B", (0, 2, 1))]:
    R = blowup(nm)
    print([len(R.I[k]) for k in range(3)])
    analyse(R, a, y, z, nm)
