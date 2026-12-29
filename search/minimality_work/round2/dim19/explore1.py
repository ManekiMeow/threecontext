from lib import *
np.set_printoptions(precision=4, suppress=True, linewidth=150)
Rs = all_reals()
for R in Rs:
    G, adj = info(R)
    print("==", R.name, "d =", R.D)
    for (X, Y, Z) in [(0, 1, 2), (0, 2, 1), (1, 2, 0)]:
        k = len(R.I[X]) + len(R.I[Y]) - proj_rank(R.V[:, np.r_[R.I[X], R.I[Y]]])
        kap, p, m, cap, secX = pair_blocks(R, X, Y)
        sig = (kap*(1-kap)).sum() - 2
        Pz = R.Pi[Z]
        pi = np.einsum('ij,ik,kj->j', p.conj(), Pz, p).real
        mu = 1 - np.einsum('ij,ik,kj->j', m.conj(), Pz, m).real
        print("  pair (%d,%d) sizes (%d,%d) third %d: k=%d blocks=%d sigma=%.4f sum(kap-1/2)^2=%.4f  tau=sum pi=%.4f sum mu=%.4f trPzcap=%.4f" % (
            X, Y, len(R.I[X]), len(R.I[Y]), len(R.I[Z]), k, len(kap), sig, ((kap-.5)**2).sum(), pi.sum(), mu.sum(),
            np.trace(cap.conj().T @ Pz @ cap).real if cap.size else 0))
        print("     kappas", np.sort(kap))
