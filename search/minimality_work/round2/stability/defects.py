from lib import *
np.set_printoptions(precision=4, suppress=True, linewidth=160)
for R in all_examples():
    Adj, G = adj(R)
    for a in range(3):
        if len(R.I[a]) != 10: continue
        A = R.I[a]; V = R.V
        EA = R.E @ V[:, A]
        mu = np.linalg.eigvalsh(4 * EA @ EA.conj().T)[::-1][:9]
        print("==", R.name, "A = ctx", a, " spectrum of 4 E Pi_A E:", mu)
        lam_a = 4 * np.linalg.norm(EA, axis=0) ** 2
        for w in range(3):
            if w == a: continue
            W = R.I[w]
            N = Adj[np.ix_(A, W)]
            f = np.array([N[:, j].sum() - 3 - lam_a[N[:, j]].sum() for j in range(len(W))])
            print("   W = ctx %d (%d): defects |N|-3-lambda: %s" % (w, len(W), np.round(np.sort(f), 3)))
            print("        |N_A(w)|: %s   lambda_w: %s" % (N.sum(0), np.round(np.array([lam_a[N[:, j]].sum() for j in range(len(W))]), 3)))
