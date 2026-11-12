"""RESULTS.md Section 3.15, Proposition 74: a global rank test for four-basis skeletons (Route A).

If four orthonormal bases of C^d with K4-free non-orthogonality skeleton G are realized, the Gram matrix
(|<x|y>|^2)/(4d) of the 4d rank-one projectors is an optimal point of theta(complement G) = 4. Its rank is
dim span{|x><x|} >= 2d - c_kl, where c_kl is the number of components of the bipartite graph between bases k and l.
So if the optimal face of theta has largest rank < 2d - c_kl, the skeleton has no realization.

For the multiplier skeletons of Sections 3.12-3.13 (Z_p, connection sets = cosets of the e-th powers) the face is
invariant under Z_p x| H_e, and so is its analytic centre. The largest rank is therefore attained at
B = sum_k delta_k I_k + sum_{k != l} beta_kl A_kl. Characters block-diagonalise B into 4 x 4 blocks: B(0), and one
block B(t_j) per coset of H_e, each occurring (p - 1)/e times.

usage: python3 ks/projector_rank.py [candidate.json ...]     (default: all ks/cayley4_candidate_*.json, ~1 minute)
"""
import glob
import json
import os
import sys

import cvxpy as cp
import numpy as np


def analyse(fn):
    d = json.load(open(fn))
    p, e = d["p"], d["e"]
    S = {}
    for key, s in d["sets"].items():
        k, l = int(key[0]), int(key[1])
        S[(k, l)] = sorted(set(x % p for x in s))
        S[(l, k)] = sorted(set((-x) % p for x in s))
    # primitive root and coset representatives of H_e
    def is_prim(g):
        x, seen = 1, set()
        for _ in range(p - 1):
            x = x * g % p
            seen.add(x)
        return len(seen) == p - 1
    g = next(a for a in range(2, p) if is_prim(a))
    reps = [pow(g, j, p) for j in range(e)]
    pairs = [(k, l) for k in range(4) for l in range(k + 1, 4)]
    for k, l in pairs:                                     # invariance check: S_kl is a union of H_e-cosets
        H = {pow(g, e * i, p) for i in range((p - 1) // e)}
        assert all((h * s) % p in set(S[(k, l)]) for s in S[(k, l)] for h in H), (fn, k, l)
    w = np.exp(2j * np.pi / p)
    per = {kl: [sum(w ** ((t * s) % p) for s in S[kl]) for t in [0] + reps] for kl in S}
    delta = cp.Variable(4)
    beta = cp.Variable(6)
    bidx = {kl: i for i, kl in enumerate(pairs)}
    blocks = []
    for j in range(e + 1):                                 # j = 0: trivial character; j >= 1: coset reps
        rows = []
        for k in range(4):
            row = []
            for l in range(4):
                if k == l:
                    row.append(delta[k])
                else:
                    b = beta[bidx[(min(k, l), max(k, l))]]
                    row.append(b * per[(k, l)][j])
            rows.append(row)
        blocks.append(cp.bmat(rows))
    cons = [cp.sum(delta) * p == 1,
            p * (cp.sum(delta) + sum(beta[bidx[kl]] * 2 * len(S[kl]) for kl in pairs)) == 4]
    herm = []
    for Bm in blocks:
        X = cp.Variable((4, 4), hermitian=True)
        cons += [X == Bm, X >> 0]
        herm.append(X)
    pr = cp.Problem(cp.Minimize(0), cons)
    pr.solve(solver="CLARABEL", tol_feas=1e-12, tol_gap_abs=1e-12, tol_gap_rel=1e-12, max_iter=500)
    if pr.status not in ("optimal", "optimal_inaccurate"):
        print(f"{fn.split('/')[-1]:34s} p={p} e={e}: face empty or solver status {pr.status} (theta < 4?)", flush=True)
        return
    mult = [1] + [(p - 1) // e] * e
    ranks, spec = [], []
    for X, mlt in zip(herm, mult):
        ev = np.linalg.eigvalsh(X.value)
        r = int((ev > 1e-7 * max(ev.max(), 1e-30)).sum())
        ranks.append(r)
        spec.append(np.round(ev, 9))
    total = sum(r * m for r, m in zip(ranks, mult))
    flat = None
    hsz = {kl: len(S[kl]) for kl in pairs}
    print(f"{fn.split('/')[-1]:34s} p={p:3d} e={e} |S_kl|={sorted(set(hsz.values()))}  max rank of theta face = {total:4d}"
          f"  (2d - 1 = {2 * p - 1}, 4d - 3 = {4 * p - 3})  block ranks {ranks}  -> "
          f"{'NOT REALIZABLE' if total < 2 * p - 1 else 'test passed'}", flush=True)
    print("      block spectra:", [list(s) for s in spec], flush=True)


files = sys.argv[1:] or sorted(glob.glob(os.path.join(os.path.dirname(os.path.abspath(__file__)), "cayley4_candidate_*.json")))
for fn in files:
    analyse(fn)
