"""Supports with an involution that exchanges two contexts and fixes the third pointwise (heuristic search, not a proof).

This is the direct generalization of the net graphs H(q,r).  Context A is a set of nA points; B and C are two copies
of a family of nB blocks (arbitrary subsets of the points).  A point is adjacent to the blocks through it, in both
copies, and a B-block is adjacent to a C-block iff the two blocks are disjoint.  The graph is triangle-free by
construction, and for a net "disjoint" means "parallel and distinct", which gives H(q,r); H33 is nA = 9, nB = 12.
Averaging over the involution splits the Lovasz program into a symmetric and an antisymmetric block:
    theta(Hbar) = max sum(cA) + 2 sum(cB) + 4 sum(Y) + 2 sum(Z)   s.t.  sum(cA) + 2 sum(cB) = 1,
        [[diag(cA), sqrt2 Y], [sqrt2 Y^T, diag(cB) + Z]] >= 0,   diag(cB) - Z >= 0,
with Y supported on the incidences and Z symmetric and supported on the disjoint pairs.  In normalized form the two
conditions read 2 N^T N - 1 <= Zhat <= 1; for H(q,r) this is the inequality r(q-2) >= 2(q-1).

The script anneals over incidence matrices (flip one to three incidences per move).

  OMP_NUM_THREADS=1 python3 search/swap30.py SEED STEPS nA nB

Results (search/symmetric30.log).  Positive control (9, 12, 12): one of two chains of 20000 steps reaches theta = 3 on
twelve 3-point blocks with four blocks through every point, i.e. it rediscovers H33 from a random start.
Sizes (10,10,10), (11,10,10), (12,10,10) and (10,11,11): no value 3 was found; see the log for the best values."""
import sys, json
import numpy as np, cvxpy as cp

nA, nB = int(sys.argv[3]), int(sys.argv[4])
cA = cp.Variable(nA); cB = cp.Variable(nB); Y = cp.Variable((nA, nB)); Z = cp.Variable((nB, nB), symmetric=True)
mY = cp.Parameter((nA, nB)); mZ = cp.Parameter((nB, nB))
r2 = np.sqrt(2)
prob = cp.Problem(cp.Maximize(cp.sum(cA) + 2 * cp.sum(cB) + 4 * cp.sum(Y) + 2 * cp.sum(Z)),
                  [cp.sum(cA) + 2 * cp.sum(cB) == 1, cp.multiply(mY, Y) == 0, cp.multiply(mZ, Z) == 0,
                   cp.bmat([[cp.diag(cA), r2 * Y], [r2 * Y.T, cp.diag(cB) + Z]]) >> 0, cp.diag(cB) - Z >> 0])


def theta(M):
    mY.value = (1 - M).astype(float); mZ.value = ((M.T @ M) > 0).astype(float)
    prob.solve(solver=cp.CLARABEL)
    return prob.value


def full_graph(M):
    """Adjacency matrix on nA + 2 nB vertices, for independent checks with a generic theta routine."""
    N = nA + 2 * nB
    A = np.zeros((N, N), dtype=int)
    A[:nA, nA:nA + nB] = M; A[:nA, nA + nB:] = M
    A[nA:nA + nB, nA + nB:] = ((M.T @ M) == 0)
    return A + A.T


def ok(M):
    return M.sum(0).min() >= 1 and M.sum(1).min() >= 1


if __name__ == '__main__':
    seed, steps = int(sys.argv[1]), int(sys.argv[2])
    rng = np.random.default_rng(seed)
    M = np.zeros((nA, nB), dtype=int)
    for L in range(nB): M[rng.choice(nA, 3, replace=False), L] = 1
    while not ok(M): M[rng.integers(nA), rng.integers(nB)] = 1
    cur = theta(M); best = cur; bestM = M.copy(); T0 = 0.02; seen = {}
    for s in range(steps):
        T = T0 * (1 - s / steps) + 1e-4
        M2 = M.copy()
        for _ in range(rng.integers(1, 4)): M2[rng.integers(nA), rng.integers(nB)] ^= 1
        if not ok(M2): continue
        key = M2.tobytes()
        if key not in seen: seen[key] = theta(M2)
        v = seen[key]
        if v >= cur or rng.random() < np.exp((v - cur) / T):
            M, cur = M2, v
            if cur > best: best, bestM = cur, M.copy()
    print(f'swap sizes=({nA},{nB},{nB}) seed={seed} steps={steps} supports={len(seen)} best theta={best:.6f} '
          f'block sizes={sorted(bestM.sum(0).tolist())} point degrees={sorted(bestM.sum(1).tolist())}')
    json.dump({'nA': nA, 'nB': nB, 'seed': seed, 'theta': best, 'M': bestM.tolist()}, open(f'swap_{nA}_{nB}_{seed}.json', 'w'))
