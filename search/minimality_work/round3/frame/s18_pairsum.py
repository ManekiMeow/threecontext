"""S18 instances: pair sum over a Z-neighbourhood = (1 - U_N)(3 - |N|) (derived from (B4) + phi_C(N) = 1 + Lemma 1.1);
 and the S18 form of the Z-condition: (1 - ||q_N||^2)(1 - 3 f_N) = 3 <s_N, q_N>^2."""
from flib import *
for nm, Y, Z in [("point-C", 1, 2), ("point-B", 2, 1)]:
    R = load(nm); Adj, G = adjacency(R); A = 0
    I, s, y, Om = frame(R, A); VA = R.V[:, I]; c = s ** 2; u = 1 - 9 * c
    Qm = y.conj().T @ y; Dl = np.abs(Qm) ** 2 - 9 * c[:, None] - 9 * c[None, :] + 1
    d = principal(R, A, Y); q = d['secX'][:, 0]; qa = np.real(VA.conj().T @ q)
    if qa @ s < 0: qa = -qa
    e1 = e2 = 0; sizes = []
    for z in R.I[Z]:
        N = np.where(Adj[I, z])[0]; sizes.append(len(N))
        ps = sum(Dl[a, b] for a, b in itertools.combinations(N, 2))
        e1 = max(e1, abs(ps - (1 - u[N].sum()) * (3 - len(N))))
        rho = (qa[N] ** 2).sum(); f = c[N].sum(); beta = qa[N] @ s[N]
        e2 = max(e2, abs((1 - rho) * (1 - 3 * f) - 3 * beta ** 2))
    print("%s: Z-nbhd sizes %s; max|pairsum - (1-U_N)(3-|N|)| = %.1e; max|(1-rho)(1-3f) - 3beta^2| = %.1e; |u - q_a^2| = %.1e" % (
        nm, sorted(sizes), e1, e2, np.abs(u - qa ** 2).max()))
