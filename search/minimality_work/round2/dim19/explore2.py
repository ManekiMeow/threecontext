from lib import *
np.set_printoptions(precision=3, suppress=True, linewidth=160)
Rs = all_reals()
for R in Rs[4:]:
    G, adj = info(R)
    print("==", R.name, "d =", R.D)
    I = R.I
    for k in range(3):
        degs = []
        for x in I[k]:
            degs.append(tuple(int(adj[x, I[l]].sum()) for l in range(3) if l != k))
        from collections import Counter
        print("  context", k, "size", len(I[k]), "degree types", sorted(Counter(degs).items()))
        print("    c:", np.round(np.sort(R.c[I[k]]), 4))
