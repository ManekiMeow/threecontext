"""(U1): pairs of a context with no common neighbour in either other context; check <b|E|a> = -(3/2)s_a s_b and
 the bound 9c_a c_b <= u_a(1-c_b).  Also count singly-uncovered pairs."""
from flib import *
for nm, R in all_examples():
    Adj, G = adjacency(R); sx = np.real(R.V.conj().T @ R.psi); EG = R.V.conj().T @ R.E @ R.V
    for k in range(3):
        o = [l for l in range(3) if l != k]
        nd = 0; ns = [0, 0]; worst = 0; slack = 9
        for a, b in itertools.combinations(R.I[k], 2):
            cov = [any(Adj[a, x] and Adj[b, x] for x in R.I[l]) for l in o]
            for i in range(2): ns[i] += (not cov[i])
            if not cov[0] and not cov[1]:
                nd += 1; worst = max(worst, abs(EG[b, a] + 1.5 * sx[a] * sx[b]))
                ua = 1 - 9 * R.c[a]; slack = min(slack, ua * (1 - R.c[b]) - 9 * R.c[a] * R.c[b])
        print("%-9s ctx %d (%2d): uncovered by ctx%d: %3d, by ctx%d: %3d, by both: %d  (identity err %.1e, min slack %s)" % (
            nm, k, len(R.I[k]), o[0], ns[0], o[1], ns[1], nd, worst, ("%.3f" % slack) if nd else "-"))
