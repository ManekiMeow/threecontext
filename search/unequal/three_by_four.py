"""List profiles in two tens with a complete three-by-four rectangle."""

from itertools import combinations_with_replacement, permutations
from pathlib import Path
import gzip
import json


def profiles():
    """Relabel the three marked rows and sort the other six columns."""
    for masks in combinations_with_replacement(range(7), 6):
        counts = tuple(masks.count(i) for i in range(7)) + (4,)
        if any(
            not any((j >> i & 1) != (j >> h & 1) for j in masks) for i in range(3) for h in range(i)
        ):
            continue

        def relabel(order):
            return tuple(
                counts[sum(1 << p for i, p in enumerate(order) if j >> i & 1)] for j in range(8)
            )

        if all(relabel(order) <= counts for order in permutations(range(3))):
            yield counts


ALLOWED = {(0, 2, 2, 0, 2, 0, 0, 4), (1, 2, 2, 0, 1, 0, 0, 4)}


def system(counts, marks=3):
    """Projection Gram matrices for marked rows and their column masks in two tens."""
    if marks not in (3, 4) or len(counts) != 1 << marks or sum(counts) != 10:
        raise ValueError("expected a count at each mask over ten columns")
    cells = [(s, m) for s, m in enumerate(counts) if m]
    size = 1 + 3 * (marks + len(cells))
    basis = iter(tuple(int(i == j) for j in range(size)) for i in range(size))
    state = next(basis)
    X = [tuple(next(basis) for _ in range(3)) for _ in range(marks)]
    Y = [tuple(next(basis) for _ in range(3)) for _ in cells]
    eq, pos = [], []

    def rest(indices):
        return tuple(v - sum(col) for v, col in zip(state, zip(*indices)))

    def g(x, y):
        return [a * d + b * c for a, b in zip(x, y) for c, d in zip(x, y)]

    def sub(v, w, a=1, b=1):
        return [a * x - b * y for x, y in zip(v, w)]

    for group in zip(*Y):
        r = rest(group)
        eq.append(g(r, r))
    for side in (X, Y):
        for j, (f, t, c) in enumerate(side):
            p = g(f, state)
            for h in (t, c):
                eq.append(sub(g(state, h), p))
            m = 1 if side is X else cells[j][1]
            pos.append(p)
            pos.append(sub(g(state, state), p, m, 9))
            if m == 1:
                eq.append(g(t, c))
            else:
                pos.append(sub(p, g(t, c), m - 1, 8))
        for i, x in enumerate(side):
            for j, y in enumerate(side):
                if i < j:
                    eq.append(g(x[0], y[0]))
                elif i == j:
                    eq.append(sub(g(x[0], y[0]), g(x[0], state)))
                for z in (1, 2):
                    eq.append(sub(g(x[z], y[z]), g(x[0], y[z])))
    f, t, c = (rest(group) for group in zip(*X))
    pos.append(sub(g(f, state), g(t, c), 9 - marks, 8))
    pos.append(sub(g(state, state), g(f, state), 10 - marks, 9))
    for i, (f, t, c) in enumerate(X):
        for (u, _), (h, projected, d) in zip(cells, Y):
            eq.extend(
                (
                    sub(g(f, h), g(t, h)),
                    sub(g(f, h), g(f, projected)),
                    sub(g(c, d), g(f, d)),
                    sub(g(c, d), g(c, h)),
                )
            )
            eq.append(g(c, h) if u >> i & 1 else g(f, h))
    return size, eq, pos


def check(size, eq, pos, multipliers):
    if not __debug__:
        raise RuntimeError("Run this checker with assertions enabled")
    assert len(multipliers) == len(eq) + len(pos)
    assert all(type(x) is int for x in multipliers)
    assert all(x <= 0 for x in multipliers[len(eq) :])
    flat = [sum(x * y for x, y in zip(multipliers, col)) for col in zip(*(eq + pos))]
    mat = [flat[i : i + size] for i in range(0, len(flat), size)]
    last = 1
    while mat:
        pivot = mat[0][0]
        assert pivot > 0
        out = []
        for r in mat[1:]:
            row = []
            for x, y in zip(r[1:], mat[0][1:]):
                q, rem = divmod(x * pivot - r[0] * y, last)
                assert rem == 0
                row.append(q)
            out.append(row)
        mat, last = out, pivot


def propose(size, eq, pos):
    import clarabel
    import numpy as np
    from scipy import linalg, sparse

    j, i = np.tril_indices(size)
    w = np.where(i == j, 1.0, 2**0.5)
    array = np.array(eq + pos)[:, i * size + j].T * w[:, None]
    _, r, p = linalg.qr(array[:, : len(eq)], pivoting=True, mode="economic")
    piv = p[np.abs(np.diag(r)) > 1.0e-9]
    cols = list(piv) + list(range(len(eq), len(eq + pos)))
    m = len(cols)
    a = sparse.vstack(
        [sparse.eye(m, format="csc")[len(piv) :], sparse.csc_matrix(-array[:, cols])], format="csc"
    )
    v = np.concatenate([np.zeros(len(pos)), -(i == j).astype(float)])
    cfg = clarabel.DefaultSettings()
    cfg.verbose = False
    cfg.max_threads = 1
    cones = [clarabel.NonnegativeConeT(len(pos)), clarabel.PSDTriangleConeT(size)]
    result = clarabel.DefaultSolver(
        sparse.csc_matrix((m, m)), np.zeros(m), a, v, cones, cfg
    ).solve()
    for scale in [100, 10000, 10**9]:
        cert = [0] * len(eq + pos)
        for h, x in zip(cols, result.x):
            z = round(x * scale)
            cert[h] = z if h < len(eq) else min(z, 0)
        try:
            check(size, eq, pos, cert)
            return cert
        except AssertionError:
            pass
    raise ValueError("no certificate")


def run(generate=False):
    path = Path(__file__).with_suffix(".json.gz")
    data = {} if generate else json.loads(gzip.decompress(path.read_bytes()))
    tested = 0
    for ds in profiles():
        if ds in ALLOWED:
            continue
        key = "".join(map(str, ds))
        args = system(ds)
        if generate:
            data[key] = propose(*args)
        check(*args, data[key])
        tested += 1
    if generate:
        path.write_bytes(gzip.compress(json.dumps(data).encode(), mtime=0))
    print(tested, "excluded profiles")


if __name__ == "__main__":
    import sys

    run("--generate" in sys.argv)
