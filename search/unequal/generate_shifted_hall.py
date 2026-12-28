"""Optional construction of the four certificates with CVXPY and Clarabel.

This script prints candidate multipliers to stdout and diagnostics to stderr.
Only verify_shifted_hall.py is required for the proof.
"""

import sys

import numpy as np
from verify_shifted_hall import verify
import cvxpy as cp
import json


def cert(m, contacts):
    n = 2**m
    rows = range(n)
    cols = range(n, n + m)
    allin = range(n + m)
    d = 1 + 3 * (m + n)
    f = lambda i: 1 + 3 * i
    p = lambda i: 2 + 3 * i
    t = lambda i: 3 + 3 * i

    def E(i, j, c=1):
        A = np.zeros((d, d), dtype=int)
        A[i, j] += c
        A[j, i] += c
        return A

    zero = []

    def add(A):
        if np.any(A):
            zero.append(A)

    for i in allin:
        for v in (f, p, t):
            add(E(0, v(i)) - E(f(i), f(i)))
        add(E(p(i), t(i)))
        for j in allin:
            add(E(f(i), p(j)) - E(p(i), p(j)))
            if (i < n) == (j < n):
                add(E(f(i), t(j)) - E(t(i), t(j)))
                if i < j:
                    add(E(f(i), f(j)))
            else:
                add(E(f(i), t(j)) - E(f(i), f(j)))
    for i in rows:
        if i < n - 1:
            add(E(f(i), f(i)) - sum(E(f(i), f(j)) for j in cols))
        for j in cols:
            if i == n - 1:
                if j < n + contacts:
                    add(E(p(i), p(j)))
                elif contacts == 1:
                    add(E(f(i), f(j)))
            elif ((i + 1) >> (j - n)) & 1:
                add(E(p(i), p(j)))
            else:
                add(E(f(i), f(j)))
    W = (
        m * E(0, 0)
        - (8 + m) * sum(E(f(i), f(i)) for i in rows)
        + 8 * sum(E(p(i), t(j)) for i in rows for j in rows)
    )
    # Matrix M= W + sum y_j Z_j
    A = np.array(zero).reshape(len(zero), d * d).T
    y = cp.Variable(len(zero))
    l = cp.Variable()
    cond = [W + cp.reshape(A @ y, (d, d), order="C") >> l * np.eye(d)]
    P = cp.Problem(cp.Maximize(l), cond)
    P.solve(solver="CLARABEL", tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    print(
        m,
        contacts,
        P.status,
        P.value,
        "maxy",
        np.max(np.abs(y.value)) if y.value is not None else -1,
        flush=True,
        file=sys.stderr,
    )
    if y.value is not None:
        for h in range(1, 30):
            scale = 2**h
            r = np.rint(scale * y.value).astype(int)
            M = scale * W + (A @ r).reshape(d, d)
            if np.linalg.eigvalsh(M)[0] > 0:
                print(
                    "scale", scale, "least", np.linalg.eigvalsh(M)[0], flush=True, file=sys.stderr
                )
                return dict(m=m, contacts=contacts, scale=scale, coef=r.tolist())


if __name__ == "__main__":
    certs = [cert(m, c) for m in [2, 3] for c in [1, 2]]
    from contextlib import redirect_stdout

    with redirect_stdout(sys.stderr):
        for candidate in certs:
            verify(candidate)
    print(json.dumps(certs))
