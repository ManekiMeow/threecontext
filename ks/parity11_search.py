"""Optional numerical search for parity11.py witnesses.

Usage: python parity11_search.py fresh-output-file.txt
Requires NumPy and SciPy. Only a file passing the exact checker is retained.
"""

from pathlib import Path
import sys
import warnings

import numpy as np
from scipy.linalg import null_space
from scipy.optimize import linprog, OptimizeWarning

from parity11 import check, equations, gram, moment


def model():
    eq = list(equations())
    keys = sorted(set().union(*eq))
    assert len(keys) == 119 and keys[0] == moment(())
    A = np.array([[e[t] for t in keys] for e in eq], dtype=float)
    # Affine parameters with tr(I) = 1.
    U = null_space(A)
    P = np.column_stack((U @ U[0] / (U[0] @ U[0]), U @ null_space(U[[0]])))
    blocks = {}
    for k, n in [(3, 87), (5, 45)]:
        M = np.zeros((n, n, len(keys)))
        for i, j, c, e in gram(k):
            for m, z in e.items():
                M[i, j, keys.index(m)] = M[j, i, keys.index(m)] = z * (c if i == j else c // 2)
        # Scale the rows using the largest absolute coefficient in each.
        scale = np.sqrt(np.maximum(np.max(np.abs(M), axis=(1, 2)), 1.0))
        blocks[k] = (M / scale[:, None, None] / scale[None, :, None], scale)

    # Condition the affine problem using the Frobenius norms of the two blocks.
    L = np.vstack([M.reshape((-1, len(keys))) for M, _ in blocks.values()]) @ P
    V, s, W = np.linalg.svd(L[:, 1:], full_matrices=False)
    D = P[:, 1:] @ (W.T / s)
    origin = P[:, 0] - D @ (V.T @ L[:, 0])
    N = np.column_stack((origin, D * np.linalg.norm(L[:, 0] - V @ (V.T @ L[:, 0]))))
    q = 2 * 462 * N[keys.index(moment((31,)))] - N[0]
    return q, {k: (M @ N, scale) for k, (M, scale) in blocks.items()}


def search(filename, precision=30):
    q, blocks = model()
    d = len(q)
    cuts = [q / np.linalg.norm(q)]
    vectors = [None]
    y = np.eye(d)[0]
    for step in range(150):
        for k, (M, scale) in blocks.items():
            vals, V = np.linalg.eigh(M @ y)
            last = -np.inf
            for value, v in zip(vals, V.T):
                if value >= -1.0e-14:
                    break
                if value - last < 1.0e-13:
                    continue
                last = value
                u = v / scale
                w = np.rint(precision * u / np.max(np.abs(u))).astype(int)
                p = np.einsum("i,ijt,j->t", w * scale, M, w * scale)
                if np.linalg.norm(p) > 1.0e-13:
                    cuts.append(p / np.linalg.norm(p))
                    vectors.append((k, w))
        # Maximise a common slack on all the nonnegative tests to date.
        C = np.array(cuts)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", OptimizeWarning)
            r = linprog(
                [-1.0] + [0.0] * (d - 1),
                A_ub=np.c_[np.ones(len(C)), -C[:, 1:]],
                b_ub=C[:, 0],
                bounds=[(None, None)] + [(-1.0e3, 1.0e3)] * (d - 1),
                method="highs-ds",
                options={"threads": 1},
            )
        assert r.success
        y[1:] = r.x[1:]
        print(step, len(C), "tests, slack", r.x[0])
        if r.x[0] < -1.0e-8 and np.max(np.abs(y)) < 999:
            chosen = [vectors[i] for i in np.flatnonzero(r.ineqlin.marginals < -1.0e-9) if i]
            with filename.open("x") as f:
                for k, w in chosen:
                    print(k, *w, file=f)
            try:
                check(filename)
            except Exception:
                filename.unlink()
                raise
            return
    raise RuntimeError("No certificate. Try increasing precision.")


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 2:
        raise SystemExit("Run with assertions enabled and a fresh output filename.")
    search(Path(sys.argv[1]))
