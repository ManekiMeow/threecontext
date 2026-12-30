"""Optional numerical generation of certificates. Use a fresh directory
containing check.py and build.py with NumPy, SciPy, CVXPY and Clarabel."""

from check import check, inputs, CASES
from pathlib import Path
import json
import lzma
import numpy as np
from scipy import sparse, linalg
import cvxpy as cp


def make(inputs, d, reduce=False):
    B, L, H, n, w = inputs

    def mat(rows):
        a, b, c = [], [], []
        for i, r in enumerate(rows):
            for j, v in r.items():
                a.append(i)
                b.append(j)
                c.append(v)
        return sparse.csc_matrix((c, (a, b)), shape=(len(rows), n), dtype=float)

    z = cp.Variable(n)
    t = cp.Variable()
    if reduce:
        E = mat(L).toarray()
        _, R, piv = linalg.qr(E.T, mode="economic", pivoting=True)
        order = piv[abs(R.diagonal()) > 1e-8]
        print("rank", len(order), "of", len(L), flush=True)
        coeff = 1 / np.maximum(np.linalg.norm(E[order], axis=1), 1)
        Eq = sparse.csc_matrix(E[order] * coeff[:, None])
    else:
        Eq = mat(L)
        order = np.arange(len(L))
        coeff = np.ones(len(L))
    cons = [z[w] == 1, Eq @ z == 0, mat(H) @ z >= t]
    for m, rows in B:
        cons.append(cp.reshape(mat(rows) @ z, (m, m), order="C") >> t * np.eye(m))
    P = cp.Problem(cp.Maximize(t), cons)
    val = P.solve(
        solver="CLARABEL",
        max_threads=1,
        tol_gap_abs=1e-8,
        tol_gap_rel=1e-8,
        tol_feas=1e-8,
        max_iter=80,
        verbose=False,
    )
    print("val", val, flush=True)
    if val is None or val >= -1e-8:
        return
    F = []
    scale = 10**13
    for b in cons[3:]:
        a, v = np.linalg.eigh(b.dual_value)
        M = v.T * np.sqrt(np.maximum(a, 0))[:, None]
        F.append([[round(float(x) * scale) for x in row] for row in M if row.any()])
    y = [0] * len(L)
    for i, x in zip(order, coeff * cons[1].dual_value):
        y[i] = round(-float(x) * scale**2)
    Z = [round(max(float(x), 0) * scale**2) for x in cons[2].dual_value]
    c = [y, Z, F]
    s, r = check(inputs, c)
    print(s, r, s + d * r, flush=True)
    if s + d * r < 0:
        return c


if __name__ == "__main__":
    for name in CASES:
        if Path(f"t{name}.xz").exists():
            continue
        print(name, flush=True)
        cert = make(inputs(name), 10, reduce=True)
        if not cert:
            print("FAIL", name, flush=True)
            continue
        with lzma.open(f"t{name}.xz", "wt") as f:
            json.dump(cert, f, separators=(",", ":"))
