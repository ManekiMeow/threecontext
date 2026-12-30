"""Optional search with NumPy, SciPy, CVXPY and Clarabel. See hidden.md."""

from hidden import check, case, cases, degrees, degree8, degree18, degree23
from math import ceil
from pathlib import Path
import numpy as np, json, lzma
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
        max_threads=1,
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
    for k, m, d, a in cases + degrees:
        degree = (k, m, d, a) in degrees
        name = "degree" if degree else "hidden"
        certificate = make(case(k, m, d, a, degree), ceil(m / d))
        if not certificate:
            raise RuntimeError("No exact certificate obtained")
        with lzma.open(Path(__file__).with_name(f"{name}{k}.xz"), "wt") as f:
            json.dump(certificate, f, separators=(",", ":"))
    certificate = make(degree8(), 23)
    if not certificate:
        raise RuntimeError("No exact certificate obtained")
    with lzma.open(Path(__file__).with_name("degree8.xz"), "wt") as f:
        json.dump(certificate, f, separators=(",", ":"))
    for test, inputs in degree18():
        certificate = make(inputs, 19)
        if not certificate:
            raise RuntimeError("No exact certificate obtained")
        with lzma.open(Path(__file__).with_name(f"degree18_{test}.xz"), "wt") as f:
            json.dump(certificate, f, separators=(",", ":"))
    for test, inputs in degree23():
        certificate = make(inputs, 24)
        if not certificate:
            raise RuntimeError("No exact certificate obtained")
        with lzma.open(Path(__file__).with_name(f"degree23_{test}.xz"), "wt") as f:
            json.dump(certificate, f, separators=(",", ":"))
