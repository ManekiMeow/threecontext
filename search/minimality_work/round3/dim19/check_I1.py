# Identity I1 (any d): for a in A and another context B,
#   L := sum_{b != b' in N_B(a)} conj(O_ba) O_b'a T_bb'   (T_bb' = <g_b|Pi_A Pi_C + Pi_C Pi_A|g_b'>)
#      = (1/4)||(1-Pi_B) g_a||^2 - ||E g_a||^2 + ||E Pi_B g_a||^2 =: R.
# Also report the sign of R (positivity would forbid degree-1 neighbourhoods).
from lib import *
for R_ in all_reals():
    G, adj = info(R_)
    E = R_.E
    errs = []; Rs = []
    for k in range(3):
        for l in range(3):
            if l == k: continue
            m = 3 - k - l
            A, B = R_.I[k], R_.I[l]
            PiA, PiB, PiC = R_.Pi[k], R_.Pi[l], R_.Pi[m]
            Tm = R_.V.conj().T @ (PiA @ PiC + PiC @ PiA) @ R_.V
            for a in A:
                g = R_.V[:, a]
                Nb = [b for b in B if adj[a, b]]
                L = 0
                for b in Nb:
                    for bp in Nb:
                        if b != bp:
                            L += np.conj(G[b, a]) * G[bp, a] * Tm[b, bp]
                pb = PiB @ g
                r = 0.25 * np.linalg.norm(g - pb)**2 - np.linalg.norm(E @ g)**2 + np.linalg.norm(E @ pb)**2
                errs.append(abs(L - r)); Rs.append(r)
    Rs = np.array(Rs)
    print("%-28s max|L-R| %.1e   R in [%.4f, %.4f]  (#R<=0: %d of %d)" % (R_.name, max(errs), Rs.min(), Rs.max(), (Rs <= 1e-12).sum(), len(Rs)))
