"""seven3: check of the compressed dual bound CD and its corollary CD-RATIO on all test realizations of
round3/verify-d20/rlz.py (base, extra incl. degenerate, splits), every ordered pair (W, X) with all c_W > 0.
CD:       tr|Y| >= (3/4) s^T V s / ||P V P||  for real symmetric V supported on D_X-edges (P = I - s s^T),
CD-RATIO: tr|Y| >= (3/4) sum_a c_a c(D(a)) / max_a (c_a + c(Cov(a))),
where Y = Pi_W Pi_X Pi_W - Pi_W/4 - (3/4)P in the W-basis, D(a) = D_X-neighbours, Cov(a) = W - D(a) - a.
Also checks the two inputs: Y s = 0 and Y_ab = -(3/4) s_a s_b on D_X-edges."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
rng = np.random.default_rng(3)
npairs = 0; nnon = 0; err_ys = 0.; err_d = 0.; worst_cd = 9.; worst_ratio = 9.; gain = []
for R in base_realizations() + extra_realizations() + split_realizations():
    R = fix_phases(R); G = R.V.conj().T @ R.V; adj = np.abs(G) > 1e-9
    for k in range(3):
        W = list(R.I[k])
        if R.c[W].min() < 1e-12: continue
        s = np.sqrt(R.c[W]); c = R.c[W]; n = len(W)
        VW = R.V[:, W]
        for X in range(3):
            if X == k: continue
            Yop = R.Pi[k] @ R.Pi[X] @ R.Pi[k] - R.Pi[k] / 4 - .75 * R.P
            Y = VW.conj().T @ Yop @ VW; Y = (Y + Y.conj().T) / 2
            tr = np.abs(np.linalg.eigvalsh(Y)).sum()
            N = adj[np.ix_(W, R.I[X])].astype(int); D = (N @ N.T == 0); np.fill_diagonal(D, False)
            npairs += 1
            err_ys = max(err_ys, np.abs(Y @ s).max())
            if D.any():
                err_d = max(err_d, np.abs((Y + .75 * np.outer(s, s))[D]).max())
            if not D.any(): continue
            nnon += 1
            P = np.eye(n) - np.outer(s, s)
            # CD-RATIO with V = (s s^T) o A_D
            V = np.outer(s, s) * D
            num = .75 * s @ V @ s; den = np.abs(np.linalg.eigvalsh(P @ V @ P)).max()
            cov = (~D) & ~np.eye(n, dtype=bool)
            ratio_bound = .75 * sum(c[a] * c[D[a]].sum() for a in range(n)) / max(c[a] + c[cov[a]].sum() for a in range(n))
            worst_ratio = min(worst_ratio, tr - ratio_bound)
            worst_cd = min(worst_cd, tr - num / den)
            gain.append((num / den, ratio_bound, .75 * s @ V @ s / np.abs(np.linalg.eigvalsh(V)).max(), tr, R.name[:38], n, len(R.I[X])))
            # random V supported on D
            iu = np.argwhere(np.triu(D))
            for t in range(30):
                Vr = np.zeros((n, n))
                for (a, b) in iu:
                    Vr[a, b] = Vr[b, a] = rng.normal() + (1.0 if t % 2 else 0.0)
                num = .75 * s @ Vr @ s; den = np.abs(np.linalg.eigvalsh(P @ Vr @ P)).max()
                if den > 1e-12: worst_cd = min(worst_cd, tr - abs(num) / den)
print("ordered pairs:", npairs, " with D-edges:", nnon)
print("max |Y s| = %.2e   max |Y_ab + (3/4)s_a s_b| on D-edges = %.2e" % (err_ys, err_d))
print("min over pairs and V of tr|Y| - CD bound = %.4e  (must be >= 0)" % worst_cd)
print("min of tr|Y| - CD-RATIO bound = %.4e  (must be >= 0)" % worst_ratio)
g = sorted(gain, key=lambda t: -t[0])[:6]
print("largest CD bounds (V = ss^T o A_D): [CD with P, CD-RATIO, plain-norm bound, tr|Y|]")
for t in g: print("  %.4f  %.4f  %.4f  %.4f  %s |W|=%d |X|=%d" % t)
