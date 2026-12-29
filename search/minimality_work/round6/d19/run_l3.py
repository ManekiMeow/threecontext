import time
from sdp_budget import solve
for (u, up) in ((0.22, 0.22), (0.3, 0.3), (0.5, 0.45)):
    c = ((1-u)/9, (1-up)/9); t0 = time.time()
    r2 = solve(c, 3, hyp=("YZ",), budgets="XYZ")
    print("L3 u %.2f u' %.2f  hyp + budgets: %s %+.5f (%.1fs)" % (u, up, r2[0], r2[1], time.time()-t0), flush=True)
