from lp_ab import *
for a,bB in ((.1,.5),(.02,.5),(.228,.51)):
    r, B, A = solve(a, bB, full=True); NB = len(B[0]); print("shape", a, bB, "max pairs", -r.fun)
    for i in np.where(r.x > 1e-6)[0]:
        if i < NB: print("  b w=%.3f n=%d u=%.2f phi=%.3f y=%.3f lam=%.3f U=%.3f" % (r.x[i], B[0][i], B[1][i], B[3][i], B[4][i], B[5][i], B[6][i]))
        else: j = i-NB; print("  a w=%.3f n=%d u=%.2f U=%.2f f=%.3f" % (r.x[i], A[0][j], A[1][j], A[3][j], A[4][j]))
