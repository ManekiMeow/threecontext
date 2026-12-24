"""Guidance only: tr|Y| = |k8^2-1/4| + |k9^2-1/4| for the three tail pairs of generic rank-two seven-plane models."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from synth_rk2 import build_general, orth
rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 11)
def trY(Q1, Q2, dim1):
    sv = np.linalg.svd(Q1.conj().T @ Q2, compute_uv=False)
    sv = np.concatenate([sv, np.zeros(max(0, dim1 - len(sv)))])[:dim1]
    return np.abs(sv ** 2 - 0.25).sum(), sv
best = (-1, None); cnt = 0; cnt_all = 0
for trial in range(int(sys.argv[1])):
    n, k = [(4, 2), (5, 2), (6, 2), (5, 3), (6, 3), (6, 4)][trial % 6]
    M = build_general(n, k, rng, real=(trial % 2 == 0))
    PR = M['Rb'] @ M['Rb'].conj().T
    A, B, C = orth(PR @ M['SA']), orth(PR @ M['SB']), orth(PR @ M['SC'])
    tAB, _ = trY(A, B, 2); tAC, _ = trY(A, C, 2); tBC, _ = trY(B, C, 2)
    mn = min(tAB, tAC, tBC); cnt_all += 1
    if min(tAB, tAC) >= 0.5: cnt += 1
    if mn > best[0]: best = (mn, (n, k, round(tAB, 3), round(tAC, 3), round(tBC, 3)))
print("models", cnt_all, " #(trY_AB>=1/2 and trY_AC>=1/2) =", cnt, "  best min over three pairs:", best)
