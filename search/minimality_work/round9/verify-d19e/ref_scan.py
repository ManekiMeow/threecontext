"""Referee's independent scan of the scalar degree-one constraint system behind D19E-NB7 / D19E-NBTHR / D19E-SCAN.
Variables c_b in (0, 1/9], q in (0,1), c_a = q c_b, m = m(N_A(b) - a) in [k/9 - c_a, min(k/9, 1 - c_a)] (D19E-MRANGE),
3.83(b): c_a/(1-c_a) <= c_b(1-9c_b)/(1-3c_b)^2 (so also c_a <= 1/25).
lambda = c_b(1-3mu) - c_a(1-mu), mu = m/(1-c_a);
rho_1 = 2 c_b sqrt(2 q (1-c_b) mu (1-mu))  (3.116(e));
rho_2 = s_b sqrt((1-c_a) mu (1-mu)) sqrt(1 - 9c_b - q(1-3c_b)^2/(1-c_a))  (second bound of D19E-B2).
System S1: |lambda| <= rho_1 (what NB7/NBTHR use).  System S2: |lambda| <= min(rho_1, rho_2).
Reports, for n = 2..10, the smallest feasible q on the grid, and the largest feasible c_a, c_b."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np, sys

cb_grid = np.unique(np.concatenate([np.geomspace(1e-6, 1/9, 400), np.linspace(0.002, 1/9, 400)]))
q_grid = np.concatenate([np.linspace(1e-4, 0.4, 4000), np.linspace(0.4, 0.9999, 1000)])
t_grid = np.concatenate([[0.0, 1e-6, 1e-3], np.linspace(0, 1, 61)[1:-1], [1 - 1e-3, 1 - 1e-6, 1.0]])
thr = {2: 0.24231, 5: 0.064830, 6: 0.286421}
ns = [int(a) for a in sys.argv[1:]] or list(range(2, 11))
Q, T = np.meshgrid(q_grid, t_grid, indexing='ij')
for n in ns:
    k = n - 1
    res = {"S1": [9.0, -1.0, -1.0], "S2": [9.0, -1.0, -1.0]}
    for cb in cb_grid:
        CA = Q * cb
        ok83 = CA / (1 - CA) <= cb * (1 - 9 * cb) / (1 - 3 * cb) ** 2
        lo = np.maximum(k / 9 - CA, 1e-15); hi = np.minimum(k / 9, 1 - CA)
        M = lo + T * (hi - lo)
        valid = ok83 & (hi >= lo)
        MU = M / (1 - CA)
        lam = cb * (1 - 3 * MU) - CA * (1 - MU)
        x = np.clip(MU * (1 - MU), 0, None)
        rho1 = 2 * cb * np.sqrt(2 * Q * (1 - cb) * x)
        rho2 = np.sqrt(cb) * np.sqrt((1 - CA) * x) * np.sqrt(np.clip(1 - 9 * cb - Q * (1 - 3 * cb) ** 2 / (1 - CA), 0, None))
        f1 = valid & (np.abs(lam) <= rho1 * (1 + 1e-12))
        f2 = valid & (np.abs(lam) <= np.minimum(rho1, rho2) * (1 + 1e-12))
        for name, f in (("S1", f1), ("S2", f2)):
            if f.any():
                r = res[name]; r[0] = min(r[0], Q[f].min()); r[1] = max(r[1], CA[f].max()); r[2] = max(r[2], cb)
    out = []
    for name in ("S1", "S2"):
        r = res[name]
        out.append("%s: min q %.5f, max c_a %.4f, max c_b %.4f" % (name, r[0], r[1], r[2]) if r[1] >= 0 else "%s: infeasible" % name)
    flag = ""
    if n in thr and res["S1"][1] >= 0 and res["S1"][0] < thr[n]: flag = "  <-- BELOW CLAIMED THRESHOLD %.5f" % thr[n]
    print("n=%2d  %s ; %s%s" % (n, out[0], out[1], flag)); sys.stdout.flush()
