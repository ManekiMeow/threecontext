"""One integer dual for a superset of columns in a ten-row matrix."""

from itertools import combinations
from math import sqrt

from four_cycle import check_positive


def bases(rows, n):
    # Vectors (i,j,s) encode e_i + s e_j.
    yield [(i, b, -1) for b, m in ((0, 10), (10, n)) for i in range(b + 1, b + m)]
    # Nonempty maximal zero rectangles with both sides nonempty.
    right = {frozenset(range(n))}
    for R in rows:
        right |= {V - R for V in right}
    for V in sorted(tuple(sorted(v)) for v in right if v):
        U = [i for i, R in enumerate(rows) if R.isdisjoint(V)]
        if U:
            yield [(i, U[0], -1) for i in U[1:]] + [(j + 10, U[0], 1) for j in V]


def propose(rows, n):
    # Proposal routine adapted from ../reflected_31.py.
    import clarabel
    import numpy as np
    from scipy import sparse

    # Try D with diagonal zero, D_ab=-1 on every incidence, and
    # (D-I) positive semidefinite on all the specified subspaces.
    edges = {(i, j + 10) for i, R in enumerate(rows) for j in R}
    free = (p for p in combinations(range(10 + n), 2) if p not in edges)
    index = {p: k for k, p in enumerate(free)}
    ii, jj, val, rhs, cones = [], [], [], [], []
    for basis in bases(rows, n):
        cones.append(clarabel.PSDTriangleConeT(len(basis)))
        for j, (u, v, x) in enumerate(basis):
            for i, (l, r, y) in enumerate(basis[: j + 1]):
                w = 1 if i == j else sqrt(2)
                b = 0
                for p, q, c in [(u, l, 1), (u, r, y), (v, l, x), (v, r, x * y)]:
                    pair = min(p, q), max(p, q)
                    if p == q or pair in edges:
                        b -= w * c
                    else:
                        ii.append(len(rhs))
                        jj.append(index[pair])
                        val.append(-w * c)
                rhs.append(b)
    variables = len(index)
    mat = sparse.csc_matrix((val, (ii, jj)), shape=(len(rhs), variables))
    cfg = clarabel.DefaultSettings()
    cfg.verbose = False
    cfg.max_threads = 1
    sol = clarabel.DefaultSolver(
        sparse.csc_matrix((variables, variables)),
        np.zeros(variables),
        mat,
        np.array(rhs),
        cones,
        cfg,
    ).solve()

    D = [[0] * (10 + n) for _ in range(10 + n)]
    for i, j in edges:
        D[i][j] = D[j][i] = -20
    for (i, j), k in index.items():
        D[i][j] = D[j][i] = round(20 * sol.x[k])
    return D


def verify(rows, n, D):
    assert len(rows) == 10 and len(D) == 10 + n and all(len(row) == 10 + n for row in D)
    assert all(type(x) is int for row in D for x in row)
    assert all(D[i][j] == D[j][i] for i, j in combinations(range(10 + n), 2))
    assert all(D[i][i] == 0 for i in range(10 + n))
    assert all(D[i][j + 10] == -20 for i, row in enumerate(rows) for j in row)
    for basis in bases(rows, n):
        check_positive(
            [
                [
                    D[i][k] + s * D[j][k] + t * D[i][l] + s * t * D[j][l]
                    for k, l, t in basis
                ]
                for i, j, s in basis
            ]
        )
