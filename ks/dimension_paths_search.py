"""Optional SDP search for dimension_paths.py.

Run python ks/dimension_paths_search.py p97 fresh-file.txt.xz
with NumPy, SciPy and SCS. Only the integer replay gives a proof.
"""

from collections import Counter
from pathlib import Path
import sys
import time
from dimension_paths import add, check, Model, save
import numpy as np
from scipy import sparse
import scs


def freq(B):
    """Split a cyclic real Gram matrix into harmonics. U lifts a test
    on the realified Fourier block back to the original real coordinates.
    """
    n, h = B.n, B.h
    if h == 1 and not B.fixed:
        yield [[col[0] for col in row] for row in B.rows], np.eye(n)
        return
    f = int(bool(B.fixed))
    for k in range(h // 2 + 1):
        angle = (np.arange(h) * k % h) * (2 * np.pi / h)
        z = np.exp(1j * angle)
        U = np.kron(np.eye(n), z[:, None])
        d = int(f and k == 0)
        c = 0 < 2 * k < h
        m = n * (1 + c) + d
        matrix = [[Counter() for j in range(i + 1)] for i in range(m)]
        if d:
            matrix[0][0] = B.fixed[0]
            for i, x in enumerate(B.fixed[1:]):
                add(matrix[i + 1][0], np.sqrt(h), x)
        for i, line in enumerate(B.rows):
            for j, seq in enumerate(line):
                cell = Counter()
                for w, x in zip(z, seq):
                    add(cell, w, x)
                for r, val in cell.items():
                    if abs(val.real) > 1e-10:
                        matrix[i + d][j + d][r] = val.real
                        if c:
                            matrix[i + n][j + n][r] = val.real
                    if c and i != j and abs(val.imag) > 1e-10:
                        matrix[i + n][j][r] = val.imag
                        matrix[j + n][i][r] = -val.imag
        U = (np.c_[U.real, -U.imag] * np.sqrt(2 / h)) if c else U.real / np.sqrt(h)
        U = np.pad(U, ((f, 0), (d, 0)))
        if d:
            U[0, 0] = 1
        yield matrix, U


def search(model, it=13000, eps=8.0e-9, steps=14, verbose=False):
    """Return an exact lower bound and integer tests for the supplied model."""
    o = model
    t0 = time.time()
    blocks = list(o.build())
    n = max(o.keys.values(), default=2) + 1
    if verbose:
        print(n, "entries and", len(blocks), "blocks")
    # The SCS convention scales off-diagonals of symmetric matrices
    # by sqrt(2). Delta is the first free variable and is minimized.
    I = []
    J = []
    V = []
    rhs = []
    actions = []
    for ib, B in enumerate(blocks):
        for M, U in freq(B):
            actions.append((ib, U))
            for j in range(len(M)):
                for i in range(j, len(M)):
                    row = M[i][j]
                    a = 1 if i == j else 2**0.5
                    for k, v in row.items():
                        if k >= 2 and v:
                            I.append(len(rhs))
                            J.append(k - 2)
                            V.append(-a * v)
                    rhs.append(a * row.get(1, 0))
    A = sparse.csc_matrix((V, (I, J)), shape=(len(rhs), n - 2))
    b = np.array(rhs)
    c = np.zeros(n - 2)
    c[0] = 1
    solver = scs.SCS(
        dict(A=A, b=b, c=c),
        dict(s=[U.shape[1] for _, U in actions]),
        eps_abs=eps,
        eps_rel=eps,
        max_iters=it,
        verbose=verbose,
    )
    r = solver.solve()
    y = r["y"]
    if not np.all(np.isfinite(y)):
        raise ValueError("No finite dual point returned")
    A = A.tocsr()
    # Factor each dual Gram matrix as L L^T and keep its active columns.
    pos = 0
    cells = []
    for a, U in actions:
        m = U.shape[1]
        i, j = np.triu_indices(m)
        offset = pos + len(i)
        scale0 = np.where(i == j, 1.0, np.sqrt(2.0))
        Z = np.zeros((m, m))
        Z[i, j] = Z[j, i] = y[pos:offset] / scale0
        w, W = np.linalg.eigh(Z)
        live = w > 1.0e-13
        if live.any():
            L = W[:, live] * np.sqrt(w[live])
            ix = np.arange(pos, offset)
            T = np.zeros((m, m), int)
            T[i, j] = T[j, i] = ix
            A0 = A[ix]
            col = np.unique(A0.indices)
            if len(col):
                mat = A0[:, col].toarray() / scale0[:, None]
                mat = mat[T - pos]
                cells.append((a, U, ix, i, j, scale0, L, col, mat))
        pos = offset
    # Use damped least squares to reduce cancellation error. In each
    # block the differential of <M, L L^T> is 2 <M L, dL>. The
    # normal equations sum the contributions over all active blocks.
    best = -np.inf
    for iteration in range(steps + 1):
        y = np.zeros_like(b)
        for a, U, ix, i, j, scale0, L, col, mat in cells:
            y[ix] = (L @ L.T)[i, j] * scale0
        rr = A.T @ y + c
        if rr[0] < 1:
            estimate = o.p * (1 + (-y @ b - np.linalg.norm(rr[1:], 1)) / (1 - rr[0]))
            if verbose:
                print(iteration, "estimate", estimate, "time", time.time() - t0)
            if estimate > best:
                best = estimate
                tests = []
                for a, U, ix, i, j, scale0, L, col, mat in cells:
                    for v in (U @ L).T:
                        tests.append((a, [round(float(z) * 10**11) for z in v]))
        if iteration == steps or np.linalg.norm(rr, 1) < 1.0e-10:
            break
        H = np.zeros((len(c), len(c)))
        for *_, L, col, mat in cells:
            v = mat.transpose(0, 2, 1) @ L
            J = v.transpose(0, 2, 1).reshape(-1, len(col))
            H[np.ix_(col, col)] += J.T @ J
        step = np.linalg.solve(H + np.eye(len(c)) * 1.0e-11, rr * 0.5)
        for *_, L, col, mat in cells:
            L -= (mat @ step[col]) @ L
    if not np.isfinite(best):
        raise ValueError("Dual bound unavailable")
    return check(blocks, tests, o.p), tests


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 3:
        raise SystemExit("Pass a graph name and a fresh output filename with assertions enabled.")
    model = Model(sys.argv[1])
    bound, tests = search(model, verbose=True)
    print("D/r >=", bound)
    save(Path(sys.argv[2]), tests)
