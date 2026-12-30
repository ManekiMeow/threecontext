"""Optional numerical generation of certificates. Use a fresh directory
containing check.py and build.py with NumPy, SciPy, CVXPY and Clarabel."""

from check import check, limits, cases
from pathlib import Path
import json
import lzma
import numpy as np
from scipy import sparse
import cvxpy as cp


def make(inputs, d):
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
    cons = [z[w] == 1, mat(L) @ z == 0, mat(H) @ z >= t]
    for m, rows in B:
        cons.append(cp.reshape(mat(rows) @ z, (m, m), order="C") >> t * np.eye(m))
    P = cp.Problem(cp.Maximize(t), cons)
    val = P.solve(
        solver="CLARABEL",
        tol_gap_abs=1e-10,
        tol_gap_rel=1e-10,
        tol_feas=1e-10,
        max_iter=400,
    )
    print("val", val, flush=True)
    if val is None or val >= -1e-8:
        return
    F = []
    scale = 10**11
    for b in cons[3:]:
        a, v = np.linalg.eigh(b.dual_value)
        M = v.T * np.sqrt(np.maximum(a, 0))[:, None]
        F.append([[round(float(x) * scale) for x in row] for row in M if row.any()])
    y = [round(-float(x) * scale**2) for x in cons[1].dual_value]
    Z = [round(max(float(x), 0) * scale**2) for x in cons[2].dual_value]
    c = [y, Z, F]
    s, r = check(inputs, c)
    print(s, r, s + d * r, flush=True)
    if s + d * r < 0:
        return c


if __name__ == "__main__":
    Path("cases").mkdir()
    Path("four").mkdir()
    for name, k, a, d, x in cases():
        print(name, k, a, d, x, flush=True)
        c = make(limits(k, a, d, x), d)
        if not c:
            raise RuntimeError("Unable to certify this case")
        if c:
            with lzma.open(name + ".xz", "xt") as f:
                json.dump(c, f, separators=(",", ":"))
