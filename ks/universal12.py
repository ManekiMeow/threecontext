"""Reproduce the rational separation used in universal12.md.

The verifier uses the Python standard library. Optional generation additionally
uses numpy, scipy, and clarabel. No optimization is needed for verification.
"""

from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import isqrt
from pathlib import Path
import gzip
import json
import sys

A = Q(3, 4)
CUTS = [Q(t, 1000) for t in (790, 840, 930)]
DEN = 10**9
FILE = Path(__file__).with_suffix(".json.gz")


def down(x):
    return Q(x * DEN // 1, DEN)


def up(x):
    return -down(-x)


@lru_cache(None)
def root(x):
    return Q(isqrt(x * DEN**2 // 1), DEN)


def high(x):
    return root(x) + Q(1, DEN)


def types():
    for h, j in combinations_with_replacement(range(3, 6), 2):
        if h + j > 8:
            continue
        top = min(1, (9 - (h + j) * A) ** 2 / 9)
        if h == 3:
            top = min(top, Q(968, 1000), (9 - j * A) ** 2 / 36)
        if top < A:
            continue
        cuts = [A] + [x for x in CUTS if A < x < top] + [Q(top)]
        for lo, hi in zip(cuts, cuts[1:]):
            assert lo < hi
            yield h, j, lo, hi


def box(tri):
    lo = [e[2] for e, k in tri]
    hi = [e[3] for e, k in tri]
    for _ in range(3):
        for i, ((h, j, _, _), k) in enumerate(tri):
            s = 3 * root(lo[i])
            b = 9 - (h + j - 1) * A
            hi[i - 1] = min(hi[i - 1], 2 * (b - s) - lo[i - 2])
            hi[i - 2] = min(hi[i - 2], 2 * (b - s) - lo[i - 1])
            if hi[i - 1] < lo[i - 1] or hi[i - 2] < lo[i - 2]:
                return None
            if s > k - 1:
                lo[i - 1] = max(lo[i - 1], down((s - k + 1) ** 2 / hi[i - 2]))
                lo[i - 2] = max(lo[i - 2], down((s - k + 1) ** 2 / hi[i - 1]))
            hi[i] = min(
                hi[i],
                up((2 * b - lo[i - 1] - lo[i - 2]) ** 2 / 36),
                up((high(hi[i - 1] * hi[i - 2]) + k - 1) ** 2 / 9),
            )
            if any(l > u for l, u in zip(lo, hi)):
                return None
    return lo, hi


def raw():
    """Each column lists equality, upper-bound and objective coefficients."""
    flags = []
    for E in types():
        h, j, L, U = E
        for k in sorted({h, j}):
            flags.append((E, k))
        for q in (L, U):
            eq, le = defaultdict(int), defaultdict(int)
            role = None
            if (h, j, q) == (3, 3, A):
                role = "A"
            if (h, j, q) == (4, 4, 1):
                role = "C"
            le["both", E] = 3 * root(q) - 9
            for k in (h, j):
                eq["phase", E, k] += 3 * q
                eq["occ", E, k, q] += k
                le["lower", E, k] += 3 * root(q)
                if k == 3:
                    le["three", E] += 33 * q - 144
            yield eq, le, 1 - 11 * q / 9, role

    anchor = None
    for idx, tri in enumerate(combinations_with_replacement(flags, 3)):
        bounds = box(tri)
        if bounds is None:
            continue
        lo, hi = bounds
        error = sum((u - l) ** 2 / (32 * l * root(l)) for l, u in zip(lo, hi))
        count4 = sum(k == 4 for e, k in tri)
        cases = (1,) if any(k == 3 for e, k in tri) else (1, -1)
        for sign in cases:
            key = idx, sign
            for p in product(*zip(lo, hi)):
                eq, le = defaultdict(int), defaultdict(int)
                for i, (E, k) in enumerate(tri):
                    h, j, L, U = E
                    q, t, u = p[i], p[i - 1], p[i - 2]
                    S = (t + u) / 2
                    r = 3 * root(q)
                    eq["occ", E, k, L] -= (U - q) / (U - L)
                    eq["occ", E, k, U] -= (q - L) / (U - L)
                    le["both", E] += S
                    le["lower", E, k] -= S
                    if k == 3:
                        le["three", E] += 38 * S
                    le[key, "residual", i] = (9 * q + t * u - (9 - S - 2 * r) ** 2) / 6
                    le[key, "grade", i] = (9 * q + t * u - (k - 1) ** 2) / 6
                    le[key, "mates", i] = S + r + (h + j - 1) * A - 9
                    if k == 4:
                        le["charge", E] -= Q(54, 100) * max(0, t * u - A)
                le[key, "cap"] = -high(p[0] * p[1] * p[2]) - error
                if count4:
                    le[key, "low"] = Q(3, 32)
                role = None
                if p == (A, A, 1) and [e[:2] for e, k in tri] == [
                    (3, 3),
                    (3, 3),
                    (4, 4),
                ]:
                    role = "R"
                    anchor = key
                yield eq, le, 0, role
            if count4:
                le = defaultdict(int)
                le[key, "low"] = -1
                for E, k in tri:
                    if k == 4:
                        le["charge", E] += 1
                yield {}, le, 0, None
            eq, le = defaultdict(int), defaultdict(int)
            for i, (E, k) in enumerate(tri):
                eq["phase", E, k] -= sign
                le[key, "residual", i] = -sign
                le[key, "grade", i] = -sign
            le[key, "cap"] = sign
            if count4:
                le[key, "low"] = -sign
            yield eq, le, 0, ("T" if key == anchor else None)


def columns():
    cols = list(raw())
    core = {role: (eq, le, cost) for eq, le, cost, role in cols if role}
    assert sum(bool(role) for eq, le, cost, role in cols) == len(core) == 4
    first = next(E for tag, E, *rest in core["A"][0] if tag == "occ")
    last = next(E for tag, E, *rest in core["C"][0] if tag == "occ")
    ratio = dict(A=Q(1, 3), C=Q(1, 8), R=1, T=A)
    eq0, le0 = defaultdict(int), defaultdict(int)
    for role, (eq, le, cost) in core.items():
        for key, x in eq.items():
            eq0[key] += ratio[role] * x
        for key, x in le.items():
            le0[key] += ratio[role] * x
    assert not any(eq0.values())
    assert max(le0.values()) <= 0
    assert sum(ratio[k] * data[2] for k, data in core.items()) == 0
    drop = {k for k, x in le0.items() if x < 0}
    print("Dropped", len(drop), "slack rows", flush=True)
    for eq, le, cost, role in cols:
        if role:
            continue
        a = -Q(eq.get(("occ", first, 3, A), 0), 6)
        c = -Q(eq.get(("occ", last, 4, 1), 0), 8)
        t = (eq.get(("phase", first, 3), 0) + 6 * A * a) / 2
        e2, l2 = defaultdict(int, {"count": 1}), defaultdict(int)
        e2.update(eq)
        l2.update(le)
        for k, r in [("A", a), ("C", c), ("T", t)]:
            if r:
                for key, x in core[k][0].items():
                    e2[key] += r * x
                for key, x in core[k][1].items():
                    l2[key] += r * x
                cost += r * core[k][2]
        for key in drop:
            l2.pop(key, None)
        yield e2, l2, cost


def rows():
    ids = [{}, {}]
    for eq, le, cost in columns():
        data = []
        for t, col in enumerate((eq, le)):
            for name, val in col.items():
                if val:
                    j = ids[t].setdefault(name, len(ids[t]))
                    data.append((t, j, val))
        yield data, cost


def verify(cert):
    scale, weights = cert
    assert type(scale) is int and scale > 0
    assert len(weights) == 2
    assert all(type(v) is int for row in weights for v in row)
    assert min(weights[1]) >= 0
    sizes = [0, 0]
    lower = 0
    for n, (data, cost) in enumerate(rows(), 1):
        col = (scale * cost) // 1
        for t, j, x in data:
            sizes[t] = max(sizes[t], j + 1)
            col += (weights[t][j] * x) // 1
        lower = min(lower, col)
    assert sizes == list(map(len, weights))

    bound = -weights[0][0] + lower
    print(n, "columns;", sizes, "rows;", lower, "column floor")
    print(bound, ">", 0)
    assert bound > 0


def generate():
    import clarabel
    import numpy as np
    from scipy import sparse

    vals, inds, starts, cost = [[], []], [[], []], [[0], [0]], []
    for data, c in rows():
        cost.append(float(c))
        for t, j, x in data:
            vals[t].append(float(x))
            inds[t].append(j)
        for t in (0, 1):
            starts[t].append(len(vals[t]))
    n = len(cost)
    matrices = [sparse.csc_matrix(item) for item in zip(vals, inds, starts)]
    ne, ni = (m.shape[0] for m in matrices)
    M = sparse.vstack(matrices + [-sparse.eye(n)], format="csc")
    b = np.zeros(M.shape[0])
    b[0] = 1
    cones = [clarabel.ZeroConeT(ne), clarabel.NonnegativeConeT(ni + n)]
    settings = clarabel.DefaultSettings()
    settings.max_threads = 1
    settings.verbose = False
    result = clarabel.DefaultSolver(
        sparse.csc_matrix((n, n)), np.array(cost), M, b, cones, settings
    ).solve()
    print(result.status, result.obj_val, result.solve_time, flush=True)
    scale = 10**10
    cert = (
        scale,
        [
            [round(scale * z) for z in result.z[:ne]],
            [max(0, round(scale * z)) for z in result.z[ne : ne + ni]],
        ],
    )
    verify(cert)
    FILE.write_bytes(
        gzip.compress(json.dumps(cert, separators=(",", ":")).encode(), mtime=0)
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    if sys.argv[1:] == ["--generate"]:
        generate()
    else:
        verify(json.loads(gzip.decompress(FILE.read_bytes())))
