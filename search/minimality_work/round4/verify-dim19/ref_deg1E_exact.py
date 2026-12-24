# Referee remark on DEG1-E: exact value tr(P_{U'_a} E^2) = 9c_a/4 - c_a u_a / (4(1-c_a)) for every a in a 10-event
# context (span(A\a) = U'_a (+) C(psi - s_a g_a), and E(psi - s_a g_a) = -s_a E g_a).
import os, sys
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import warnings; warnings.filterwarnings("ignore")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
worst = 0; n = 0
for R in base_realizations() + extra_realizations() + split_realizations():
    R = fix_phases(R); s = (R.V.conj().T @ R.psi).real; c = s ** 2; E2 = R.E @ R.E
    for A in range(3):
        IA = list(R.I[A])
        if len(IA) != 10: continue
        for a in IA:
            others = R.V[:, [x for x in IA if x != a]]
            # U' = span(A\a) cap psi^perp
            P = others @ others.conj().T
            v = P @ R.psi; PU = P - np.outer(v, v.conj()) / np.vdot(v, v).real if np.linalg.norm(v) > 1e-12 else P
            tr = np.trace(PU @ E2).real
            u = 1 - 9 * c[a]
            pred = 9 * c[a] / 4 - (c[a] * u / (4 * (1 - c[a])))
            assert abs(pred - 2 * c[a] / (1 - c[a])) < 1e-14   # same number: = 2c_a/(1-c_a)
            worst = max(worst, abs(tr - pred)); n += 1
print("exact formula tr(P_U' E^2) = 9c_a/4 - c_a u_a/(4(1-c_a)) = 2c_a/(1-c_a): max err %.1e over %d events of 10-event contexts" % (worst, n))
