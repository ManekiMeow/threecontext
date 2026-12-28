"""Integer duals on partial support between two almost uniform tens."""

from itertools import combinations_with_replacement
from math import sqrt

from four_cycle import check_positive


def bases(rows):
    # Vectors (i,j,s) encode e_i + s e_j.
    yield [(i, b, -1) for b in (0, 10) for i in range(b + 1, b + 10)]
    # Nonempty maximal zero rectangles with both sides nonempty.
    right = {frozenset(range(10))}
    for R in rows:
        right |= {V - R for V in right}
    for V in sorted(tuple(sorted(v)) for v in right if v):
        U = [i for i, R in enumerate(rows) if R.isdisjoint(V)]
        if U:
            yield [(i, U[0], -1) for i in U[1:]] + [(j + 10, U[0], 1) for j in V]


def verify(required, possible, matrix, radius=50000):
    """Check all simultaneous support choices between required and possible.
    A positive integer radius parameter D means |10p - 1| <= 1/D.
    """
    if not __debug__:
        raise ValueError("use ordinary assertions")
    if type(radius) is not int or radius < 1:
        raise ValueError("bad denominator")
    if (
        len(required) != 10
        or len(possible) != 10
        or any(not set(s) <= set(t) <= set(range(10)) for s, t in zip(required, possible))
    ):
        raise ValueError("bad incidence bounds")
    d = matrix
    if (
        len(d) != 20
        or any(len(row) != 20 for row in d)
        or any(type(x) is not int for row in d for x in row)
    ):
        raise ValueError("expected an integer matrix of order twenty")
    if any(d[i][j] != d[j][i] for i in range(20) for j in range(i)):
        raise ValueError("not symmetric")
    if any(d[i][10 + j] for i, row in enumerate(possible) for j in row):
        raise ValueError("nonzero on a possible edge")
    if sum(radius * d[i][i] + abs(d[i][i]) for i in range(20)) >= 0:
        raise ValueError("insufficient diagonal margin")
    for basis in bases([set(x) for x in required]):
        try:
            check_positive(
                [
                    [d[i][p] + a * d[j][p] + b * d[i][q] + a * b * d[j][q] for p, q, b in basis]
                    for i, j, a in basis
                ]
            )
        except AssertionError as error:
            raise ValueError("failed positive pivot") from error
    return True


def propose(required, possible):
    """Propose an integer matrix. Always call verify before using the result."""
    import clarabel
    import numpy as np
    from scipy import sparse

    rows = [set(x) for x in required]
    large = possible
    # Fix both diagonal sums at -10 and require D-I positive semidefinite
    # on every specified subspace. The integer checker uses only D.
    edges = {(i, j + 10) for i, R in enumerate(large) for j in R}
    free = (p for p in combinations_with_replacement(range(20), 2) if p not in edges)
    index = {p: k for k, p in enumerate(free)}
    ii, jj, val, rhs, cones = [], [], [], [], []
    for basis in bases(rows):
        cones.append(clarabel.PSDTriangleConeT(len(basis)))
        for j, (u, v, x) in enumerate(basis):
            for i, (l, r, y) in enumerate(basis[: j + 1]):
                w = 1 if i == j else sqrt(2)
                b = 0
                for p, q, c in [(u, l, 1), (u, r, y), (v, l, x), (v, r, x * y)]:
                    pair = min(p, q), max(p, q)
                    if p == q:
                        b -= w * c
                    if pair not in edges:
                        ii.append(len(rhs))
                        jj.append(index[pair])
                        val.append(-w * c)
                rhs.append(b)
    cones.append(clarabel.ZeroConeT(2))
    for start in [0, 10]:
        for k in range(start, start + 10):
            ii.append(len(rhs))
            jj.append(index[k, k])
            val.append(1)
        rhs.append(-10)
    n = len(index)
    mat = sparse.csc_matrix((val, (ii, jj)), shape=(len(rhs), n))
    cfg = clarabel.DefaultSettings()
    cfg.verbose = False
    cfg.max_threads = 1
    cfg.static_regularization_constant = 1e-6
    sol = clarabel.DefaultSolver(
        sparse.csc_matrix((n, n)), np.zeros(n), mat, np.array(rhs), cones, cfg
    ).solve()
    D = [[0] * 20 for _ in range(20)]
    for (i, j), k in index.items():
        D[i][j] = D[j][i] = round(20 * sol.x[k])
    return D
