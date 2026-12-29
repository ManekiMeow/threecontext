from lib import *
np.set_printoptions(precision=4, suppress=True, linewidth=150)
for R in all_examples():
    A, G = adj(R)
    sizes = [len(I) for I in R.I]
    print("==", R.name, "d =", R.D, "sizes", sizes)
    for k in range(3):
        c = R.c[R.I[k]]
        print("  ctx %d (%d): c*9 sorted:" % (k, sizes[k]), np.sort(9 * c)[::-1][:14], " #rigid", int((np.abs(9*c-1) < 1e-9).sum()))
    for X in range(3):
        for Y in range(3):
            if X >= Y: continue
            Z = 3 - X - Y
            d = pairdata(R, X, Y)
            print("  pair (%d,%d) third %d: blocks %d, kappas %s, cap %d, secX %d, secY %d, sigma %.4f, sum(k-1/2)^2 %.4f" % (
                sizes[X], sizes[Y], sizes[Z], len(d['kap']), np.round(np.sort(d['kap']), 4), d['cap'].shape[1], d['secX'].shape[1], d['secY'].shape[1], d['sigma'], ((d['kap']-.5)**2).sum()))
