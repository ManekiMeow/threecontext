# Check: for x != x' in the same context X, with other contexts Y, Z:
#   T_xx' := <g_x|Pi_Y Pi_Z + Pi_Z Pi_Y|g_x'>   (3-path coupling)
#   |T_xx' - (9/4) s_x s_x'| <= (9/4) sqrt(delta_x delta_x'),  delta = 1/9 - c
# and if T_xx' = 0 (e.g. no 3-path x-y-z-x' or x-z-y-x') then c_x + c_x' <= 1/9.
from lib import *
import itertools
Rs = all_reals()
for R in Rs:
    G, adj = info(R)
    I = R.I
    s = np.sqrt(R.c)
    print("==", R.name, "d =", R.D, "sizes", [len(i) for i in I])
    worst = -1e9; nunc = 0; viol = 0; npairs = 0
    for k in range(3):
        l, m = [t for t in range(3) if t != k]
        Pl, Pm = R.Pi[l], R.Pi[m]
        V = R.V[:, I[k]]
        T = V.conj().T @ (Pl @ Pm + Pm @ Pl) @ V
        delta = 1/9 - R.c[I[k]]
        sk = s[I[k]]
        # combinatorial coupling: exists 3-path x - y - z - x' with y in l, z in m or reverse
        Al = adj[np.ix_(I[k], I[l])].astype(int); Am = adj[np.ix_(I[k], I[m])].astype(int)
        Alm = adj[np.ix_(I[l], I[m])].astype(int)
        P3 = Al @ Alm @ Am.T + Am @ Alm.T @ Al.T
        n = len(I[k])
        for i, j in itertools.combinations(range(n), 2):
            npairs += 1
            lhs = abs(T[i, j] - 2.25 * sk[i] * sk[j])
            rhs = 2.25 * np.sqrt(max(delta[i], 0) * max(delta[j], 0))
            worst = max(worst, lhs - rhs)
            if P3[i, j] == 0:
                nunc += 1
                if R.c[I[k]][i] + R.c[I[k]][j] > 1/9 + 1e-12:
                    viol += 1
    print("  pairs", npairs, " max(lhs-rhs) =", worst, " combinatorially uncoupled pairs:", nunc, " violations:", viol)
