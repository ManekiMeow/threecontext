"""Fit the numerical dual residual to equations, inequalities and Gram diagonals."""

import numpy as np
from scipy import sparse
from scipy.optimize import linprog

from joint_intervals import Bounds
from joint_solve import arrays, info, select_equations


def rays(s, G, sizes, diag, offsets):
    """Square the sum and difference of two columns sharing a targeted entry."""
    J = {
        j
        for k, j in s.ids.items()
        if k[:2] == ("spectral", "word")
        or k[0] in ("inc_A", "simplex", "simplex_energy", "rect_mix")
    }
    a = []
    b = []
    c = []
    for n, o in zip(sizes, offsets):
        for i in range(n):
            for j in range(i):
                idx = o + i * (i + 1) // 2 + j
                if G.indptr[idx + 1] - G.indptr[idx] == 1 and G.indices[G.indptr[idx]] in J:
                    a.append(o + i * (i + 3) // 2)
                    b.append(idx)
                    c.append(o + j * (j + 3) // 2)
    nn = len(a)
    A = sparse.coo_matrix(
        (np.tile([1, 2, 1], nn), (np.repeat(np.arange(nn), 3), np.column_stack([a, b, c]).ravel())),
        shape=(nn, G.shape[0]),
    ).tocsr()
    D = sparse.diags(np.where(diag, 1.0, -1.0))
    return sparse.vstack([A, A @ D], format="csr")


def polish(s, dual, *, intervals=False, pairs=True):
    E, P, G, sizes, diag, offsets = arrays(s)
    ye, yp, yb = (dual[k] for k in ("ye", "yp", "yb"))
    for m, off in zip(sizes, offsets):
        Y = np.zeros((m, m))
        index = np.tril_indices(m)
        part = yb[off : off + m * (m + 1) // 2]
        Y[index] = part
        Y[index[1], index[0]] = part
        vals, W = np.linalg.eigh(Y)
        part[:] = ((W * np.maximum(0, vals)) @ W.T)[index]
    sel = np.sort(select_equations(s.eq))
    U = E[sel]
    T = rays(s, G, sizes, diag, offsets) if pairs else sparse.csr_matrix((0, G.shape[0]))
    V = sparse.vstack([P, G[diag], T @ G], format="csr")

    def scale(A):
        return 1 / np.maximum(1, abs(A).max(axis=1).toarray().ravel())

    ee, vv = scale(U), scale(V)
    U = sparse.diags(ee) @ U
    V = sparse.diags(vv) @ V
    r = E.T @ ye + P.T @ yp + G.T @ (np.where(diag, 1.0, 2.0) * yb)
    weight = 1 / max(1e-16, max(abs(r[1:])))
    r0 = r[0]
    r[0] = 0
    bounds = [(1, 1)] + [(-10, 10)] * (len(s.ids) - 1)
    if intervals:
        b = Bounds(s)
        b.refine(4)
        bounds = [(x / b.D, y / b.D) for x, y in zip(b.lo, b.hi)]
    info("LP", U.shape, V.shape, weight, r0)
    result = linprog(
        -r * weight,
        -V,
        np.zeros(V.shape[0]),
        U,
        np.zeros(U.shape[0]),
        bounds,
        method="highs-ipm",
        options=dict(
            threads=1,
            primal_feasibility_tolerance=1e-8,
            dual_feasibility_tolerance=1e-9,
            ipm_optimality_tolerance=1e-9,
        ),
    )
    if result.fun is None:
        raise ValueError(result.message)
    info("LP", result.message, r0 - result.fun / weight)
    ye[sel] += result.eqlin.marginals * ee / weight
    z = -result.ineqlin.marginals * vv / weight
    yp += np.maximum(0, z[: len(yp)])
    end = len(yp) + int(diag.sum())
    yb[diag] += np.maximum(0, z[len(yp) : end])
    yb += (T.T @ np.maximum(0, z[end:])) / np.where(diag, 1.0, 2.0)
