"""Referee: on the 21 test realizations of round3/verify-d20/rlz.py, list (|X|, r_X = rank E|S_X) for every context with 10 events;
the r2gap claims need r = 2 and n_t in {5, 6}."""
import sys
sys.path.insert(0, "/home/user/threecontext/search/minimality_work/round3/verify-d20")
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations
for R in base_realizations() + extra_realizations() + split_realizations():
    out = []
    for kx, I in enumerate(R.I):
        if len(I) != 10: continue
        S = np.linalg.qr(R.V[:, I])[0]; ES = R.E @ S
        sv = np.linalg.svd(ES, compute_uv=False); r = int((sv > 1e-8).sum())
        out.append((kx, len(I), r))
    print("%-55s sizes %s  10-contexts (ctx, |X|, r): %s" % (R.name[:55], tuple(len(I) for I in R.I), out))
