from lib import *
from collections import Counter
np.set_printoptions(precision=4, suppress=True, linewidth=160)
for R in all_reals():
    G, adj = info(R)
    print("==", R.name, "d =", R.D, "rank", proj_rank(R.V))
    for k in range(3):
        l, m = [t for t in range(3) if t != k]
        degs = Counter()
        for x in R.I[k]:
            degs[(int(adj[x, R.I[l]].sum()), int(adj[x, R.I[m]].sum()))] += 1
        print("  ctx %d (size %d): types (deg to %d, deg to %d):" % (k, len(R.I[k]), l, m), sorted(degs.items()))
        print("     c in [%.4f, %.4f]" % (R.c[R.I[k]].min(), R.c[R.I[k]].max()))
