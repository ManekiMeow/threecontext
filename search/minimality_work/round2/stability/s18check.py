from lib import *
np.set_printoptions(precision=4, suppress=True, linewidth=160)
def s18(R, a, y, z, name):
    Adj, G = adj(R); A, Y, Z = R.I[a], R.I[y], R.I[z]
    d = pairdata(R, a, y)
    assert len(d['kap']) == 8 and d['secX'].shape[1] == 1, (len(d['kap']), d['secX'].shape)
    q = d['secX'][:, 0]
    s = np.sqrt(R.c); V = R.V
    alpha = q.conj() @ V[:, A]; t = np.linalg.norm(R.Pi[z] @ q) ** 2; r = R.Pi[z] @ q
    theta = r.conj() @ V[:, Y]; beta = q.conj() @ V[:, Z]
    print("==", name, " t = %.6f  sum|theta|^2 = %.2e  sum|beta|^2 = %.6f  sum|alpha|^2 = %.6f" % (t, (abs(theta)**2).sum(), (abs(beta)**2).sum(), (abs(alpha)**2).sum()))
    print("   |alpha|^2 - (1-9c):", np.abs(np.abs(alpha)**2 - (1 - 9 * R.c[A])).max())
    # edge formulas
    e1 = max(abs(G[A[i], Y[j]] - (3*s[A[i]]*s[Y[j]] + 2*np.conj(alpha[i])*theta[j])) for i in range(len(A)) for j in range(len(Y)) if Adj[A[i], Y[j]])
    e2 = max(abs(G[A[i], Z[j]] - (3*s[A[i]]*s[Z[j]] + np.conj(alpha[i])*beta[j])) for i in range(len(A)) for j in range(len(Z)) if Adj[A[i], Z[j]])
    print("   edge formula errors A-Y %.1e  A-Z %.1e" % (e1, e2))
    xi = np.vstack([s[A], alpha])  # 2 x 10
    print("   Parseval xi xi^* - I:", np.abs(xi @ xi.conj().T - np.eye(2)).max())
    NY = Adj[np.ix_(A, Y)]; NZ = Adj[np.ix_(A, Z)]
    errY = 0; errZ = 0; errnY = 0; errnZ = 0
    for j in range(len(Y)):
        N = NY[:, j]; Gm = xi[:, N] @ xi[:, N].conj().T
        errY = max(errY, np.abs(Gm @ np.array([3*s[Y[j]], 2*theta[j]]) - np.array([s[Y[j]], 0])).max())
        lam = (abs(alpha[N])**2).sum(); cy = R.c[Y[j]]
        errnY = max(errnY, abs(N.sum() - (3 + lam + 4*lam*abs(theta[j])**2/cy)))
    for j in range(len(Z)):
        N = NZ[:, j]; Gm = xi[:, N] @ xi[:, N].conj().T
        errZ = max(errZ, np.abs(Gm @ np.array([3*s[Z[j]], beta[j]]) - np.array([s[Z[j]], beta[j]])).max())
        lam = (abs(alpha[N])**2).sum(); cz = R.c[Z[j]]
        errnZ = max(errnZ, abs(N.sum() - (3 + lam - abs(beta[j])**2*(1-lam)/cz)))
    print("   Gamma eqs errors Y %.1e Z %.1e ; |N| formula errors Y %.1e Z %.1e" % (errY, errZ, errnY, errnZ))
    MY = V[:, A].conj().T @ R.Pi[y] @ V[:, A]; MZ = V[:, A].conj().T @ R.Pi[z] @ V[:, A]
    al = alpha
    fY = 0.25*np.eye(10) + 0.75*np.outer(s[A], s[A]) - 0.25*np.outer(al.conj(), al)
    fZ = 0.25*np.eye(10) + 0.75*np.outer(s[A], s[A]) + (t-0.25)*np.outer(al.conj(), al)
    print("   M_Y formula err %.1e, M_Z formula err %.1e" % (np.abs(MY - fY).max(), np.abs(MZ - fZ).max()))
    # R-part norms
    Pt = np.eye(R.D) - R.P
    for j in range(8):
        Pt = Pt - np.outer(d['p'][:, j], d['p'][:, j].conj()) - np.outer(d['m'][:, j], d['m'][:, j].conj())
    rn = np.array([np.linalg.norm(Pt @ V[:, x])**2 for x in range(R.n)])
    print("   ||R-part||^2 - (1-9c) max err %.1e" % np.abs(rn - (1 - 9*R.c)).max())
s18(blowup("point-C"), 0, 1, 2, "blow-up point-C, Y=12, Z=13")
s18(blowup("point-B"), 0, 2, 1, "blow-up point-B, Y=12, Z=13")
