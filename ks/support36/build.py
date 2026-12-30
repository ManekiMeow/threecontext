"""Optional numerical search for integer certificates. Run in this directory."""

import gzip
import json
import os
import sys
from pathlib import Path

for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from scipy import sparse
import scs
import time

from check import cases, case_name, system, check


def build(labels):
    t0 = time.time()
    n, nvars, eq, blocks = system(labels)
    print(
        "System",
        case_name(labels),
        n,
        nvars,
        len(eq),
        "time",
        round(time.time() - t0, 2),
        flush=True,
    )
    rows, cols, coeff, rhs = [], [], [], []
    for i, (row, b) in enumerate(eq):
        for j, c in row:
            rows.append(i)
            cols.append(j)
            coeff.append(c)
        rhs.append(float(b))

    # SCS packs lower triangles columnwise, scaling off-diagonals by sqrt(2).
    # Its matrix has the negative of each matrix expression below the equations.
    offset = len(eq)
    for size, block in blocks:
        for (i, j), terms in block.items():
            pos = offset + j * size - j * (j + 1) // 2 + i
            multiplier = -1 if i == j else -np.sqrt(2)
            for k, c in terms:
                rows.append(pos)
                cols.append(k)
                coeff.append(c * multiplier)
        num = size * (size + 1) // 2
        offset += num
        rhs.extend([0.0] * num)

    A = sparse.csc_matrix((coeff, (rows, cols)), shape=(offset, nvars))
    cone = {"z": len(eq), "s": [size for size, _ in blocks]}
    data = {"A": A, "b": np.array(rhs), "c": np.zeros(nvars)}
    solver = scs.SCS(
        data,
        cone,
        eps_abs=1e-10,
        eps_rel=1e-10,
        eps_infeas=1e-6,
        max_iters=int(os.getenv("ITERS", "2000")),
        verbose=False,
    )
    r = solver.solve()
    y = r["y"]
    print(
        "Status",
        case_name(labels),
        r["info"]["status"],
        r["info"]["iter"],
        r["info"]["res_pri"],
        r["info"]["dobj"],
        round(time.time() - t0, 2),
        flush=True,
    )
    if "infeasible" not in r["info"]["status"]:
        return

    # Round factors so the exact test uses positive semidefinite matrices.
    scale = 10**8
    linear = [round(float(t) * scale**2) for t in y[: len(eq)]]
    factors = []
    offset = len(eq)
    for size, _ in blocks:
        R = np.zeros((size, size))
        for j in range(size):
            for i in range(j, size):
                R[i, j] = R[j, i] = y[offset] / (1 if i == j else np.sqrt(2))
                offset += 1
        eigenvalues, Q = np.linalg.eigh(R)
        F = np.rint(Q * np.sqrt(np.maximum(0, eigenvalues)) * scale)
        factors.append(F.astype(np.int64).tolist())
    cert = [linear, factors]
    print(case_name(labels), *check(labels, cert), flush=True)
    with gzip.open(case_name(labels) + ".json.gz", "wt", compresslevel=5) as f:
        json.dump(cert, f, separators=(",", ":"))


if __name__ == "__main__":
    for v in cases():
        name = case_name(v)
        if name in ("135777", "357777"):
            continue
        if len(sys.argv) > 1 and name not in sys.argv[1:]:
            continue
        if not Path(name + ".json.gz").exists():
            build(v)
