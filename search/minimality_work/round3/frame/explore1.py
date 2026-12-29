"""Exploration of the nine-block instance (10,11,29): frame data, pair sums per neighbourhood, uncovered pairs."""
from flib import *
np.set_printoptions(precision=4, suppress=True, linewidth=170)

R = load("10_11_29")
Adj, G = adjacency(R)
a = [k for k in range(3) if len(R.I[k]) == 10][0]
I, s, y, Om = frame(R, a)
c = s ** 2; u = 1 - 9 * c
print("A sizes", [len(R.I[k]) for k in range(3)], "A =", a)
print("u_a:", u, "sum", u.sum())
print("Omega spectrum:", np.sort(np.linalg.eigvalsh(Om))[::-1][:9], "tr Om^2 =", np.trace(Om @ Om).real)
YY = y.conj().T @ y
Dl = np.abs(YY) ** 2 - 9 * c[:, None] - 9 * c[None, :] + 1
np.fill_diagonal(Dl, 0)
print("sum_{a<b} Dl =", Dl.sum() / 2, " (trOm^2-1)/2 =", (np.trace(Om @ Om).real - 1) / 2)
for (Y, Z) in [(b, cc) for b in range(3) for cc in range(3) if b != a and cc != a and b != cc]:
    P = principal(R, a, Y); Q = principal(R, a, Z)
    print("\n=== Y = ctx %d (%d events), Z = ctx %d (%d events)" % (Y, len(R.I[Y]), Z, len(R.I[Z])))
    print(" (A,Y) kappa:", np.sort(P['kap']), "sigma_AY = %.4f" % P['sigma'], "secA", P['secX'].shape[1], "secY", P['secY'].shape[1])
    print(" (A,Z) lambda:", np.sort(Q['kap']), "sigma_AZ = %.4f" % Q['sigma'])
    NZ = Adj[np.ix_(I, R.I[Z])]
    cov = np.zeros((10, 10), int)
    tot = 0
    for j, z in enumerate(R.I[Z]):
        N = list(np.where(NZ[:, j])[0])
        ps = sum(Dl[x, w] for x, w in itertools.combinations(N, 2))
        for x, w in itertools.combinations(N, 2): cov[x, w] += 1; cov[w, x] += 1
        tot += ps
        print("  z=%2d |N|=%d N=%s f=%.4f c_z=%.4f pairsum=%.5f" % (z, len(N), N, c[N].sum(), R.c[z], ps))
    U = [(x, w) for x, w in itertools.combinations(range(10), 2) if cov[x, w] == 0]
    print(" uncovered pairs:", U, " Dl:", [round(Dl[x, w], 4) for x, w in U])
    print(" over-covered:", [(x, w, cov[x, w]) for x, w in itertools.combinations(range(10), 2) if cov[x, w] > 1])
    print(" sum_z pairsum =", tot, " ; sum_U Dl =", sum(Dl[x, w] for x, w in U))
