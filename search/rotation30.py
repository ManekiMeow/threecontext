"""Supports with an automorphism of order 3 that rotates the contexts A -> B -> C -> A (heuristic search, not a proof).

Write the vertices as (x, k), x = 0..n-1, k in Z_3, with the automorphism (x, k) -> (x, k+1).  The graph is a digraph D
on n points: (x, k) ~ (y, k+1) iff x -> y.  It is triangle-free iff D has no loop and no directed triangle, and it is
maximal within this family iff additionally every ordered pair x != y has either the arc x -> y or a path y -> z -> x.
Averaging over the automorphism makes the optimal Lovasz matrix block-circulant with blocks (C, Y, Y^T), C = diag(c),
Y real and supported on D, so
    theta(Hbar) = max 1 + 6 sum(Y)   s.t.  3 sum(c) = 1,  C + Y + Y^T >= 0,  C + w Y + conj(w) Y^T >= 0,  w = exp(2 pi i/3).
For a realization, N = C^(-1/2) Y C^(-1/2) has numerical range inside the triangle with vertices 1, w, conj(w), and
tr N = tr N^3 = 0, so its eigenvalues other than 1 satisfy sum(Re z^3 + 1/8) = (n - 9)/8 with every term >= 0.

The script anneals over maximal digraphs with exact moves (add an arc, break the directed triangles it creates,
re-maximalize) and solves the 10 x 10 Hermitian program for each.

  OMP_NUM_THREADS=1 python3 search/rotation30.py SEED STEPS [n]        (n = 10 by default; 20000 steps, about 8 minutes)

Results (search/rotation30_best.json, search/symmetric30.log): for n = 10, eleven of twelve chains of 20000 steps end
at the same graph up to isomorphism, with theta(Hbar) = 2.916007 (32 arcs, 96 edges); no value 3 was found.  Positive
control: for n = 13 both chains reach theta = 3."""
import sys, time, json
import numpy as np, cvxpy as cp

n = int(sys.argv[3]) if len(sys.argv) > 3 else 10
c = cp.Variable(n); Y = cp.Variable((n, n)); mask = cp.Parameter((n, n))
S = (Y + Y.T) / 2; K = (np.sqrt(3) / 2) * (Y - Y.T)
Hr = cp.diag(c) - S
prob = cp.Problem(cp.Maximize(1 + 6 * cp.sum(Y)),
                  [3 * cp.sum(c) == 1, cp.multiply(mask, Y) == 0, cp.diag(c) + 2 * S >> 0,
                   cp.bmat([[Hr, -K], [K, Hr]]) >> 0])


def theta(D):
    mask.value = (1 - D).astype(float)
    prob.solve(solver=cp.CLARABEL)
    return prob.value


def trianglefree(D):
    return np.trace(D) == 0 and np.trace(D @ D @ D) == 0


def full_graph(D):
    """Adjacency matrix of the 3n-vertex graph, for independent checks with a generic theta routine."""
    A = np.zeros((3 * n, 3 * n), dtype=int)
    for k in range(3):
        A[k * n:(k + 1) * n, ((k + 1) % 3) * n:((k + 1) % 3 + 1) * n] = D
    return A + A.T


def maximalize(D, rng):
    pairs = [(u, v) for u in range(n) for v in range(n) if u != v and not D[u, v]]
    rng.shuffle(pairs)
    for u, v in pairs:
        if not (D[v] @ D[:, u]):      # no path v -> w -> u
            D[u, v] = 1
    return D


def move(D, rng):
    D = D.copy()
    for _ in range(rng.integers(1, 3)):
        free = np.argwhere((D == 0) & ~np.eye(n, dtype=bool))
        x, y = free[rng.integers(len(free))]
        D[x, y] = 1
        for z in range(n):
            if D[y, z] and D[z, x]:
                if rng.random() < 0.5: D[y, z] = 0
                else: D[z, x] = 0
    return maximalize(D, rng)


if __name__ == '__main__':
    seed, steps = int(sys.argv[1]), int(sys.argv[2])
    rng = np.random.default_rng(seed)
    D = maximalize(np.zeros((n, n), dtype=int), rng); assert trianglefree(D)
    cur = theta(D); best = cur; bestD = D.copy(); T0 = 0.02; seen = {}
    for s in range(steps):
        T = T0 * (1 - s / steps) + 1e-4
        D2 = move(D, rng); key = D2.tobytes()
        if key not in seen: seen[key] = theta(D2)
        v = seen[key]
        if v >= cur or rng.random() < np.exp((v - cur) / T):
            D, cur = D2, v
            if cur > best: best, bestD = cur, D.copy()
    assert trianglefree(bestD)
    print(f'rotation n={n} seed={seed} steps={steps} supports={len(seen)} best theta={best:.6f} arcs={int(bestD.sum())} '
          f'out={sorted(bestD.sum(1).tolist())} in={sorted(bestD.sum(0).tolist())}')
    json.dump({'n': n, 'seed': seed, 'theta': best, 'D': bestD.tolist()}, open(f'rotation_{n}_{seed}.json', 'w'))
