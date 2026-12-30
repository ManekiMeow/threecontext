"""Optional SCS search for fourth-moment certificates.

Usage: python ks/multiplier_cycles_search.py output.txt p97 p137
Requires CVXPY, NumPy, SciPy and SCS. The verifier needs none of these.
The solver is a source of integer test vectors, never the final verdict.
"""

import argparse
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy import sparse

from multiplier_catalog import graph
from multiplier_cycles import Pattern, system, verify


def search(name, eps, iterations, scale):
    g = Pattern(graph(name))
    blocks, relations = system(g)
    n = len(g.keys)
    i, j, v = zip(*[(i, j, a) for i, row in enumerate(relations) for j, a in row])
    eq = sparse.csr_matrix((v, (i, j)), shape=(len(relations), n))
    moments = cp.Variable(n)
    constraints = [moments[0] == 0, moments[1] == 1, eq @ moments == 0]
    constraints.extend(moments[np.array(B)] >> 0 for B in blocks)
    problem = cp.Problem(cp.Minimize(0), constraints)
    problem.solve(solver="SCS", eps_infeas=eps, eps=1e-7, max_iters=iterations)
    if problem.status not in {"infeasible", "infeasible_inaccurate"}:
        raise RuntimeError(f"No certificate found for {name} ({problem.status})")

    # SCS packs equality multipliers first, then column-major lower
    # triangles of the dual PSD matrices with off-diagonal scale sqrt(2).
    dual = problem.solver_stats.extra_stats["y"]
    start = 2 + len(relations)
    multipliers = [round(float(x) * scale**2) for x in dual[2:start]]
    rows = []
    for k, block in enumerate(blocks):
        m = len(block)
        stop = start + m * (m + 1) // 2
        upper = np.zeros((m, m))
        upper[np.triu_indices(m)] = dual[start:stop]
        matrix = (upper + upper.T) / np.sqrt(2)
        matrix[np.diag_indices(m)] /= np.sqrt(2)
        start = stop
        vals, vecs = np.linalg.eigh(matrix)
        for val, vec in zip(vals, vecs.T):
            if val <= 0:
                continue
            row = [round(float(x)) for x in vec * np.sqrt(val) * scale]
            if any(row):
                rows.append([k, *row])
    assert start == len(dual)
    verify(name, multipliers, rows)
    return multipliers, rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("names", nargs="+")
    parser.add_argument("--scale", type=int, default=10**6)
    parser.add_argument("--eps", type=float, default=1e-9)
    parser.add_argument("--iterations", type=int, default=60000)
    args = parser.parse_args()
    with args.output.open("x") as f:
        for name in args.names:
            multipliers, rows = search(name, args.eps, args.iterations, args.scale)
            print(name, file=f)
            print(*multipliers, file=f)
            for row in rows:
                print(*row, file=f)
            f.flush()
