"""Optional generation of a candidate dual. The integer checker decides success."""
import json
from math import sqrt

import clarabel
import numpy as np
from scipy import sparse

from verify import FILE, problem, verify


def scale(row):
    return max(1, max(map(abs, row.values()), default=0))


def solve(system, objective=None, refine=False, *, options=None):
    n = len(system.ids)
    offsets, indices, values = [0], [], []

    def push(row, factor):
        for j, v in row.items():
            if v:
                indices.append(j)
                values.append(factor*v)
        offsets.append(len(values))

    push(system.one, 1.)
    cones = [clarabel.ZeroConeT(1+len(system.eq)),
             clarabel.NonnegativeConeT(len(system.pos))]
    for row in system.eq:
        push(row, 1/scale(row))
    for row in system.pos:
        push(row, -1/scale(row))
    for block in system.blocks:
        cones.append(clarabel.PSDTriangleConeT(len(block)))
        for j in range(len(block)):
            for i in range(j+1):
                push(block[i][j], -1 if i == j else -sqrt(2))

    a = sparse.csr_matrix((values, indices, offsets), shape=(len(offsets)-1, n)).tocsc()
    b = np.zeros(a.shape[0])
    b[0] = 1
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 1
    if refine:
        settings.direct_solve_method = 'qdldl'
        settings.iterative_refinement_stop_ratio = 1.1
        settings.iterative_refinement_max_iter = 25
        settings.tol_gap_abs = settings.tol_feas = 1e-10
    for key, value in (options or {}).items():
        setattr(settings, key, value)
    objective = np.zeros(n) if objective is None else objective
    return clarabel.DefaultSolver(sparse.csc_matrix((n, n)), objective, a, b, cones, settings).solve()


def round_dual(system, result, denominator=10**10):
    if not result.z[0] < 0:
        raise ValueError('no candidate separator')
    y = iter(np.asarray(result.z[1:]) / abs(result.z[0]))
    eq = [round(-next(y)*denominator**2/scale(row)) for row in system.eq]
    pos = [round(max(0, next(y))*denominator**2/scale(row)) for row in system.pos]
    factors = []
    for block in system.blocks:
        n = len(block)
        mat = np.empty((n, n))
        for j in range(n):
            for i in range(j+1):
                mat[i, j] = mat[j, i] = next(y)/(1 if i == j else sqrt(2))
        # Rounding a factor, instead of the matrix, preserves positivity.
        eigenvalues, vectors = np.linalg.eigh(mat)
        _, r = np.linalg.qr((vectors*np.sqrt(np.maximum(0, eigenvalues))).T)
        factors.append([[round(x*denominator) for x in row[:i+1]]
                        for i, row in enumerate(r.T)])
    return dict(equalities=eq, nonnegative=pos, factors=factors)


if __name__ == '__main__':
    s = problem()
    certificate = round_dual(s, solve(s))
    verify(s, certificate)
    FILE.write_text(json.dumps(certificate, separators=(',', ':')) + '\n')
