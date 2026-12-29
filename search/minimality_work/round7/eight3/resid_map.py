"""GUIDANCE ONLY: best pair-level residual (real case, |X| = 11) at FIXED nu with chi^2 free, using the round-6 solver
(connect8/pair_probe.py) with the nu-step frozen.  Usage: python3 resid_map.py nu seconds seed"""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
nu0 = float(sys.argv[1]); secs = float(sys.argv[2]); seed = int(sys.argv[3])
sys.argv = ["pair_probe.py", "11", "1", str(seed), "free"]
sys.path.insert(0, "/home/user/threecontext/search/minimality_work/round6/connect8")
import numpy as np
import pair_probe as pp
orig_mats = pp.mats
best = np.inf; n = 0; t0 = time.time(); bk = None
while time.time() - t0 < secs:
    k2 = pp.rng.uniform(0, 1 - nu0)
    # freeze nu: wrap mats so that any requested nu is replaced by nu0 (the solver's nu-column then vanishes)
    pp.mats = lambda nu, kap: orig_mats(nu0, kap)
    f, OA, OZ, nu, k2o, G, Kk = pp.solve(nu0, k2); n += 1
    if f < best: best = f; bk = k2o
pp.mats = orig_mats
print("nu %.3f runs %d best residual %.3e at chi^2 %.4f" % (nu0, n, best, bk))
