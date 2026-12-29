"""GUIDANCE ONLY: rerun the round-6 pair-level probe (connect8/pair_probe.py, real case, |Z| = 11) and print the
structure of the recurring near-miss (residual ~1.289e-4): nu, kappa^2, probabilities, degrees, small entries."""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.argv = ["pair_probe.py", "11", "1", sys.argv[1] if len(sys.argv) > 1 else "5", "free"]
sys.path.insert(0, "/home/user/threecontext/search/minimality_work/round6/connect8")
import numpy as np
import pair_probe as pp
secs = 50; t0 = time.time(); best = None; n = 0
while time.time() - t0 < secs:
    nu = pp.rng.uniform(0.02, 0.98); k2 = pp.rng.uniform(0.0, 1 - nu)
    out = pp.solve(nu, k2); n += 1
    if best is None or out[0] < best[0]: best = out
f, OA, OZ, nu, k2, G, Kk = best
print("runs", n, "best f", f, "nu", nu, "kappa^2", k2)
sA = OA[0]; sZ = OZ[0]; sA = sA * np.sign(sA.sum()); sZ = sZ * np.sign(sZ.sum())
print("c_a", np.round(sA**2, 4)); print("c_z", np.round(sZ**2, 4))
H = G * Kk; print("max |G o K|", np.abs(H).max())
sup = np.abs(G) > np.abs(Kk)
print("degrees n_z", sup.sum(0), "n_a", sup.sum(1))
print("min over support of |G|", np.abs(G[sup]).min(), " min off support |2K|", np.abs(2*Kk[~sup]).min())
np.save("nearmiss_best.npy", np.concatenate([OA.ravel(), OZ.ravel(), [nu, k2]]))
