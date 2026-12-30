"""Optional SCS search for the additional index-six feasibility tests."""

import argparse
from pathlib import Path
import numpy as np
from scipy import sparse
import scs

from multiplier_catalog import graph
from multiplier_cycles import Pattern
from multiplier_extended import augmented, verify


def solve(g, ps, fs, E, L, iterations):
    Ps = [(np.array(M), None) for M, _ in ps]
    Fs = [(np.array(M), None if Q is None else np.array(Q)) for M, Q in fs]
    data = []
    rhs = [0, 1]
    rows = [0, 1]
    cols = [0, 1]
    vals = [1.0, 1.0]

    def add(row):
        for j, c in row:
            rows.append(len(rhs))
            cols.append(j)
            vals.append(c)
        rhs.append(0)

    for row in E + L:
        add(row)
    z = len(E) + 2
    l = len(L)
    sizes = []
    for M, _ in Ps:
        sizes.append(len(M))
        for j in range(len(M)):
            for i in range(j, len(M)):
                add([(M[i, j], -1 if i == j else -(2**0.5))])
    H = g.h
    for M, Q in Fs:
        a = len(M)
        assert M.shape == (a, a * H)
        for k in range(H // 2 + 1):
            omega = np.exp(2j * np.pi * k * np.arange(H) / H)
            r = a if k in (0, H / 2) else 2 * a
            sizes.append(r)
            for j in range(r):
                for i in range(j, r):
                    co = omega.real if i // a == j // a else omega.imag
                    if i != j:
                        co = co * 2**0.5
                    sl = slice((j % a) * H, (j % a + 1) * H)
                    seq = list(zip(M[i % a, sl], -co))
                    if Q is not None:
                        seq += list(zip(Q[i % a, sl], co))
                    add(seq)
    A = sparse.csc_matrix((vals, (rows, cols)), shape=(len(rhs), len(g.keys)))
    A.eliminate_zeros()
    prob = dict(A=A, b=np.array(rhs, dtype=float), c=np.zeros(A.shape[1]))
    cone = dict(z=z, l=l, s=sizes)
    ret = scs.solve(
        prob, cone, eps_abs=1e-6, eps_rel=1e-6, eps_infeas=1e-9, verbose=False, max_iters=iterations
    )
    return ret["y"]


def round_certificate(g, Ps, Fs, E, L, dual, scale=10**14):
    start = 2
    weights = []
    for relations in E, L:
        w = [round(float(t) * (scale**2)) for t in dual[start : start + len(relations)]]
        start += len(relations)
        if relations is L:
            w = [max(0, t) for t in w]
        weights.append(w)

    def unpack(m):
        nonlocal start
        stop = start + m * (m + 1) // 2
        upper = np.zeros((m, m))
        upper[np.triu_indices(m)] = dual[start:stop]
        mat = (upper + upper.T) / np.sqrt(2)
        mat[np.diag_indices(m)] /= np.sqrt(2)
        start = stop
        w, B = np.linalg.eigh(mat)
        return B.T * np.sqrt(np.maximum(w[:, None], 0))

    tests = []
    for k, (M, _) in enumerate(Ps):
        for v in unpack(len(M)):
            row = [round(float(t) * scale) for t in v]
            if any(row):
                tests.append([k, *row])
    # Each Fourier test lifts to two real tests with a common wave.
    # Encode only its integer recurrence and the first two samples.
    H = g.h
    for k, (M, _) in enumerate(Fs):
        n = len(M)
        for freq in range(H // 2 + 1):
            m = n if freq == 0 or freq * 2 == H else 2 * n
            wave = np.exp(2j * np.pi * freq * np.arange(H) / H) / np.sqrt(H)
            r = round(float(2 * np.cos(2 * np.pi * freq / H)) * 10**18)
            for v in unpack(m):
                u = v[:n] + (1j * v[n:] if m > n else 0)
                a = (u[:, None] * wave[None, :2]).ravel()
                for seq in [a.real, a.imag]:
                    row = [round(float(t) * scale) for t in seq]
                    if any(row):
                        tests.append([len(Ps) + k, r, *row])
    assert start == len(dual)
    return [*weights, *tests]


def make(name, output, iterations=4000, loaded=None):
    g = Pattern(graph(name))
    params = augmented(g)
    dual = solve(g, *params, iterations) if loaded is None else loaded
    eqw, lew, *tests = round_certificate(g, *params, dual)
    verify(name, eqw, lew, tests)
    print(name, file=output)
    for row in [eqw, lew, *tests]:
        print(*row, file=output)
    output.flush()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("names", nargs="+")
    parser.add_argument("--iterations", type=int, default=4000)
    args = parser.parse_args()
    with args.output.open("x") as output:
        for name in args.names:
            make(name, output, args.iterations)
