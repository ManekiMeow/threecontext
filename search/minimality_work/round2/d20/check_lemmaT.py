# For every test realization and every context A with 10 events: rank of E on S_A, and, if the rank is 1,
# the data of Lemma T for each other context X (nu, ||Pi_X(2h - l)||).
import sys, os
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
sys.path.insert(0, "/home/user/threecontext/search")
import numpy as np
import pair_intersection as pi
reals = [pi.h33(), pi.blowup("point-C"), pi.blowup("point-B"), pi.blowup("B-C"),
         pi.certified("10_11_29"), pi.certified("11_11_16"), pi.certified("11_11_14")]
for R in reals:
    sizes = [len(I) for I in R.I]
    print(R.name, "sizes", sizes, "d", R.D)
    for k in range(3):
        if sizes[k] != 10: continue
        EA = R.E @ R.Pi[k]
        sv = np.linalg.svd(EA, compute_uv=False)
        print("  context", k, "(10 events): singular values of E Pi_A:", np.round(sv[:4], 6), "rank", int((sv > 1e-9).sum()))
        if (sv > 1e-9).sum() == 1:
            U, S, Vh = np.linalg.svd(EA); l = Vh[0].conj(); h = EA @ l  # E g = <l|g> h  for g in S_A
            # fix: E Pi_A = h l^*  ->  h = E Pi_A l
            for X in range(3):
                if X == k: continue
                nu = np.real(l.conj() @ R.Pi[X] @ l)
                T3 = np.linalg.norm(R.Pi[X] @ (2 * h - l))
                M = R.Pi[k] @ R.Pi[X] @ R.Pi[k]
                T2 = np.linalg.norm(M - (R.P + 0.25 * (R.Pi[k] - R.P - np.outer(l, l.conj())) + nu * np.outer(l, l.conj())))
                print("    X =", X, "|X| =", sizes[X], " nu = %.6f" % nu, " ||h|| = %.6f" % np.linalg.norm(h),
                      " (T2) err %.1e" % T2, " (T3) ||Pi_X(2h-l)|| = %.2e" % T3)
