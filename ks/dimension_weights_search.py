"""Optional numerical search. Pass a new file to receive the candidate JSON.

The standalone checker dimension_bounds.py verifies the saved data without
CVXPY or NumPy. Neither optimality nor convergence is needed.
"""

from pathlib import Path
import json
import sys
from itertools import combinations
import cvxpy as cp
import numpy as np
from dimension_bounds import ROOT, weighted_system, mixed_parameters
from route_b_exact import positive


def optimize_weights(adj, roots, cliques):
    """Numerical lower-bound search for a graph in allowed-overlap convention.

    roots is any orthogonal set, cliques an iterable of orthogonal sets
    (including partial ones). Returns the objective estimate and the proposed
    weights in input order. Use integer certificates for rigorous claims.
    """
    from dimension_bounds import check_clique

    roots = list(roots)
    cliques = [list(c) for c in cliques]
    if not roots or not cliques:
        raise ValueError("Provide at least one root and one clique.")
    check_clique(adj, roots)
    for c in cliques:
        check_clique(adj, c)
    labels = list(adj)
    index = {v: i for i, v in enumerate(labels)}
    inc = np.array([[int(v in c) for c in cliques] for v in labels])
    lam = cp.Variable(len(cliques), nonneg=True)
    a = inc @ lam
    objective = inc.sum(axis=0) @ lam
    constraints = [cp.sum(lam) == 1]
    for u in roots:
        N = [v for v in labels if v in adj[u] and inc[index[v]].any()]
        objective = objective + 1 - a[index[u]]
        if not N:
            continue
        w = a[[index[v] for v in N]]
        n = len(N)
        q = cp.Variable((n + 1, n + 1), symmetric=True)
        constraints += [q >> 0, q[0, 1:] == -w, cp.diag(q)[1:] == w]
        fixed = [
            (i + 1, j + 1) for i, j in combinations(range(n), 2) if N[j] in adj[N[i]]
        ]
        if fixed:
            constraints.append(q[tuple(zip(*fixed))] == 0)
        objective = objective - q[0, 0]
    prob = cp.Problem(cp.Maximize(objective), constraints)
    prob.solve(solver="SCS", eps=1.0e-6, max_iters=6000)
    if lam.value is None:
        raise ArithmeticError(f"Weight search failed ({prob.status})")
    return prob.value, lam.value


def generate(p, k):
    record = json.loads((ROOT / f"unrealizable_p{p}.json").read_text())
    N, free = weighted_system(record, k)
    n = len(N)
    q = cp.Variable((n + 1, n + 1), symmetric=True)
    a = cp.Variable(4, nonneg=True)
    idx = [v[0] for v in N]
    fixed = [
        (i, j)
        for i in range(1, n + 1)
        for j in range(i + 1, n + 1)
        if (i, j) not in free
    ]
    cons = [
        q >> 0,
        a[k] == 0,
        cp.sum(a) == 1,
        q[0, 1:] == -a[idx],
        cp.diag(q)[1:] == a[idx],
        q[tuple(zip(*fixed))] == 0,
    ]
    prob = cp.Problem(cp.Minimize(q[0, 0]), cons)
    prob.solve(solver="SCS", eps=5.0e-8, max_iters=5000)
    # Symmetrize exactly over orbit classes, then add a small multiple of
    # a strictly feasible equal-weight matrix to absorb rounding errors.
    scale = 10**8
    w = np.maximum(0, np.rint(scale * a.value).astype(np.int64))
    w[k] = 0
    Q = np.rint(q.value * scale).astype(np.int64)
    M = np.zeros_like(Q)
    reps = sorted(set(free.values()))
    orbit = {r: [] for r in reps}
    for pos, r in free.items():
        orbit[r].append(int(Q[pos]))
    values = {r: round(sum(x) / len(x)) for r, x in orbit.items()}
    for (i, j), r in free.items():
        M[i, j] = M[j, i] = values[r]
    for extra in [100, 1000, 10000, 50000, 100000, 500000]:
        b = int(Q[0, 0]) + extra * (n + 1)
        M[0, 0] = b
        weights = w + extra
        weights[k] = 0
        np.fill_diagonal(M[1:, 1:], weights[idx])
        M[0, 1:] = -weights[idx]
        M[1:, 0] = -weights[idx]
        if np.linalg.eigvalsh(M)[0] > 0.1:
            positive(M.tolist())
            return dict(
                part=k,
                bound=b,
                weights=weights.tolist(),
                free=[values[r] for r in reps],
            )
    raise ArithmeticError("Rounding unsuccessful.")


def generate_mixed(size):
    adj, W, cliques = mixed_parameters(size)
    a = {v: sum(t for t, c in cliques if v in c) for v in adj}
    data = {}
    for u in W:
        N = sorted(v for v in adj[u] if a[v] > 0)
        n = len(N)
        q = cp.Variable((n + 1, n + 1), symmetric=True)
        w = np.array([a[v] for v in N])
        fixed = [
            (i + 1, j + 1) for i, j in combinations(range(n), 2) if N[j] in adj[N[i]]
        ]
        free = [
            (i + 1, j + 1)
            for i, j in combinations(range(n), 2)
            if N[j] not in adj[N[i]]
        ]
        cons = [q >> 0, q[0, 1:] == -w, cp.diag(q)[1:] == w, q[tuple(zip(*fixed))] == 0]
        prob = cp.Problem(cp.Minimize(q[0, 0]), cons)
        prob.solve(solver="SCS", eps=1.0e-8, max_iters=6000)
        scale = 10**7
        mat = np.zeros((n + 1, n + 1), dtype=np.int64)
        mat[0, 1:] = mat[1:, 0] = -w * scale
        np.fill_diagonal(mat[1:, 1:], w * scale)
        for extra in [0.000002, 0.00001, 0.00005, 0.0001, 0.0003]:
            mat[0, 0] = round(scale * ((1 - extra) * prob.value + extra * (sum(w) + 1)))
            for x, y in free:
                mat[x, y] = mat[y, x] = round(scale * (1 - extra) * q.value[x, y])
            if np.linalg.eigvalsh(mat)[0] > 0.01:
                break
        positive(mat.tolist())
        data[u] = [int(mat[0, 0])] + [int(mat[x, y]) for x, y in free]
    return dict(scale=scale, tests=data)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    data = {p: generate(p, k) for p, k in [(41, 0), (137, 1)]}
    data.update({size: generate_mixed(size) for size in (8, 16)})
    with Path(sys.argv[1]).open("x") as f:
        json.dump(data, f, indent=2)
        f.write("\n")
