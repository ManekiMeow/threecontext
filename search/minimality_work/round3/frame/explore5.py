"""(10,11,29): for each event x outside A, A-degree, A-mass, mass in the third context, pi^A_x, <g|E|g>, nu^E."""
from flib import *
np.set_printoptions(precision=3, suppress=True, linewidth=170)
R = load("10_11_29"); Adj, G = adjacency(R)
A = R.I[0]
for k in (1, 2):
    other = 3 - k
    print("== context %d (%d events); third = %d" % (k, len(R.I[k]), other))
    for x in R.I[k]:
        NA = [a for a in A if Adj[a, x]]; NO = [w for w in R.I[other] if Adj[w, x]]
        gx = R.V[:, x]; piA = np.linalg.norm(R.Pi[0] @ gx) ** 2; Eg = R.E @ gx
        nuA = sum(abs(np.vdot(R.V[:, a], Eg)) ** 2 for a in NA)
        print(" x=%2d c=%.4f |N_A|=%d f_A=%.3f |N_O|=%2d f_O=%.3f piA=%.3f <g|E|g>=%+.3f u/4=%.4f nuE_A=%.4f ||Pi_A E g||^2=%.4f" % (
            x, R.c[x], len(NA), R.c[NA].sum(), len(NO), R.c[NO].sum(), piA, np.vdot(gx, Eg).real, (1 - 9 * R.c[x]) / 4,
            nuA, np.linalg.norm(R.Pi[0] @ Eg) ** 2))
