from lib import *
from itertools import combinations
np.set_printoptions(precision=4, suppress=True, linewidth=150)
for R in all_examples():
    Adj, G = adj(R)
    sizes = [len(I) for I in R.I]
    for a in range(3):
        if sizes[a] != 10: continue
        A = R.I[a]
        print("==", R.name, " A = ctx", a)
        for w in range(3):
            if w == a: continue
            W = R.I[w]
            N = Adj[np.ix_(A, W)]
            degA = N.sum(1); degW = N.sum(0)
            cov = sum(1 for i, j in combinations(range(10), 2) if (N[i] & N[j]).any())
            # masses
            mW = N @ R.c[W]; mA = N.T @ R.c[A]
            # edge formula errors: <a|w> - 3 s_a s_w on edges
            s = np.sqrt(R.c)
            err = [(G[x, y] - 3 * s[x] * s[y]) for x in A for y in W if Adj[x, y]]
            # common nbhd masses
            cn = [R.c[W][N[i] & N[j]].sum() for i, j in combinations(range(10), 2)]
            print("  W = ctx %d (%d): degA %s, degW hist %s, pairs covered %d/45, masses m_W(a) in [%.4f,%.4f], m_A(w) in [%.4f,%.4f]"
                  % (w, sizes[w], degA, np.bincount(degW), cov, mW.min(), mW.max(), mA.min(), mA.max()))
            print("     edge-formula errors: max |.| %.4f, rms %.4f; common-nbhd masses min %.4f max %.4f mean %.4f" % (
                np.abs(err).max(), np.sqrt(np.mean(np.abs(err) ** 2)), min(cn), max(cn), np.mean(cn)))
