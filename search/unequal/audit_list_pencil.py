"""Exact coefficient cancellation in the local list pencil, plus an optional shift probe."""

import argparse
from math import fsum

from joint_list_means import local
from joint_list_variance import stratified
from joint_spectral import degrees
import probe_five
from unequal import total


def terms(s, o):
    """Return V and L with transfer columns aligned, preserving the original basis of V.

    L is pulled back to all transfer classes using the negative sum on the
    omitted one. Its unprojected classes remain separate auxiliary columns.
    """
    V = stratified(s, o)
    L = local(s, o)
    n = len(degrees(s.views[o])) - 1
    assert len(V) == 6 + 2 * n and len(L) == 2 + 3 * n
    cols = [[(0, 1)], [(1, 1)], [], []]
    cols += [[(3 + 3 * h + j, 1)] for h in range(n) for j in (0, 1)]
    cols += [[(3 + 3 * h + j, -1) for h in range(n)] for j in (0, 1)]
    cols += [[(2 + 3 * h, 1)] for h in range(n)]
    M = [
        [total((a * b) * L[i][j] for i, a in left for j, b in right) for right in cols]
        for left in cols
    ]
    return V, M


def verify(s, V, M):
    """Check that the mixed part vanishes identically as a function of t."""
    free = {j for key, j in s.ids.items() if key[0] == "quotient"}

    def part(row):
        return {k: v for k, v in row.items() if k in free and v}

    count = 0
    for i, line in enumerate(M):
        for j, f in enumerate(line):
            g = V[i][j] if max(i, j) < len(V) else {}
            if part(f) or part(g):
                assert min(i, j) < 2 and 4 <= max(i, j) < len(V)
                assert part(f) == {k: -v for k, v in part(g).items()}
                count += 1
    return count


def probe(V, M, x):
    import numpy as np
    from scipy.optimize import minimize_scalar

    def val(block):
        return np.array([[fsum(c * x[k] for k, c in f.items()) for f in row] for row in block])

    v, m = val(V), val(M)
    n = len(v)
    J = m[n:, n:]
    eig = np.linalg.eigvalsh(J)
    if eig.min() <= 1e-10:
        print("Auxiliary block lacks a clear positive margin", eig.min())
        return
    m = m[:n, :n] - m[:n, n:] @ np.linalg.solve(J, m[n:, :n])
    if np.linalg.eigvalsh(m[2:, 2:]).min() < -1e-8:
        print("Fixed transfer principal block fails")
        return

    def loss(u):
        # Only the list-list and transfer-transfer blocks depend on t.
        z = v + m
        z[:2, :2] = v[:2, :2] + np.exp(u) * m[:2, :2]
        z[2:, 2:] = v[2:, 2:] + np.exp(-u) * m[2:, 2:]
        return np.linalg.eigvalsh(z)[0]

    grid = np.linspace(-12, 12, 121)
    best = min(range(len(grid)), key=lambda i: loss(grid[i]))
    bounds = (grid[max(0, best - 1)], grid[min(best + 1, len(grid) - 1)])
    fit = minimize_scalar(loss, method="bounded", bounds=bounds)
    print("sampled t", np.exp(fit.x), "required shift on V", -fit.fun)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case", choices=("YZ", "XYZ"))
    p.add_argument("--probe", action="store_true", help="numerical sampling with NumPy and SciPy")
    p.add_argument("--file")
    args = p.parse_args()
    s, x = probe_five.load(args.case, args.file)
    for o in sorted(s.views):
        if o[1] > o[2]:
            continue
        V, M = terms(s, o)
        count = verify(s, V, M)
        print(args.case, o, count, "entries with cancelling mixed terms")
        if args.probe:
            probe(V, M, x)


if __name__ == "__main__":
    main()
