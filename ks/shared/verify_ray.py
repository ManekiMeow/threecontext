"""Exact check of row-labelled common projector-path matrices.

Only NumPy and the standard library are required. No optimization is used.
"""

from pathlib import Path
from fractions import Fraction
import lzma, sys, math
import numpy as np
import double_check


def psd(A):
    """Prove PSD of an integer matrix by an integer Gram and exact residual.

    A row-sum-zero matrix is tested after adding the all-ones matrix.
    Scaling that matrix by the denominator improves numerical conditioning.
    """
    assert np.array_equal(A, A.T)
    n = len(A)
    assert n <= 1200 and np.max(np.abs(A)) < 2**35
    if np.all(A.sum(axis=1) == 0):
        A = A + 10000000
    scale = 2**23
    X = scale * A
    assert np.max(np.abs(X)) < 2**60
    L = np.linalg.cholesky(X.astype(float) - 2.0**40 * np.eye(n))
    assert np.max(np.abs(L)) < 2**32
    W = np.rint(L).astype(np.int64)
    # Check absolute products via Cauchy-Schwarz before multiplying.
    assert max(sum(int(v) ** 2 for v in row) for row in W) < 2**60
    R = X - W @ W.T
    gap = min(
        2 * int(row[i]) - sum(abs(int(v)) for v in row) for i, row in enumerate(R)
    )
    assert gap > 0, gap
    return gap


def verify(p=1801):
    assert p in (1801, 3457)
    assert all(p % d != 0 for d in range(2, math.isqrt(p) + 1))
    H = {pow(t, 6, p) for t in range(1, p)}
    h = len(H)
    assert p - 1 == 6 * h and p - 1 in H
    assert 25 * p < (2 * h - 1) ** 2  # 3 times the nontrivial eigenvalue bound < h
    N = sorted(a for a in H if (a - 1) % p in H)
    assert all((a - b) % p not in H for a in N for b in N)
    path = Path(__file__).with_name(f"ray_{p}.txt.xz")
    with lzma.open(path, "rt") as f:
        den = int(next(f))
        data = dict(tuple(map(int, line.split())) for line in f)
    assert 5990000000 <= den <= 6000000000
    assert all(abs(q) <= den for q in data.values())
    used = set()

    def entry(key):
        used.add(key)
        return data[key]

    inv = {t: pow(t, -1, p) for t in H}

    def triple(a, b, c):
        if (c - b) % p not in H:
            return 0
        return entry(
            min(
                (z - x) * inv[(y - x) % p] % p
                for x, y, z in (
                    (a, b, c),
                    (b, c, a),
                    (c, a, b),
                    (a, c, b),
                    (c, b, a),
                    (b, a, c),
                )
            )
        )

    def word(v, rows):
        # A key records the affine normalization and the two row inequalities.
        keys = []
        for i in range(4):
            t = 2 * int(rows[i] != rows[i - 2]) + int(rows[i - 1] != rows[i - 3])
            for s in (1, -1):
                a, b, c, d = (v[(i + j * s) % 4] for j in range(4))
                r = inv[(b - a) % p]
                u, w = (c - a) * r % p, (d - a) * r % p
                keys.append(p + 4 * (p * u + w) + t)
        return entry(min(keys))

    assert sum(triple(0, 1, c) for c in N) == den
    rem = set(range(p))
    test_count = 0
    gap = 2**60
    # Also check the constants in multiplier.md, formula (1).
    b, gamma, m = (108, Fraction(2), 82) if p == 1801 else (150, Fraction(3, 2), 256)
    assert 25 * p <= (2 * b - 1) ** 2
    assert h - b - gamma * m > 0
    assert (3 - gamma) / (3 * h) * (
        2 * b * b / (h - b - gamma * m) + 9 * h * h * m / (4 * p * (4 * h - gamma * m))
    ) <= 1
    reps = []
    R = {}
    while rem:
        r = min(rem)
        rem -= {r * t % p for t in H}
        S = sorted(t for t in H if (t - r) % p in H)
        if r == 0:
            # The matrices are circulants in a cyclic ordering of H. Only one
            # row per matrix is necessary, then rescale a general row by t.
            index = {u: j for j, u in enumerate(S)}
            shift = np.array([[index[u * inv[t] % p] for u in S] for t in S])

            def block(rows):
                return np.array([word((0, 1, 0, u), rows) for u in S], dtype=np.int64)[
                    shift
                ]

        else:

            def block(rows):
                return np.array(
                    [[word((0, t, r, u), rows) for u in S] for t in S], dtype=np.int64
                )

        D, E, U, F = (
            block(rows)
            for rows in ((0, 1, 0, 1), (0, 1, 0, 2), (0, 1, 2, 1), (0, 1, 2, 3))
        )
        W = (
            np.array([triple(0, t, r) for t in S])
            if r == 1
            else np.zeros(len(S), dtype=np.int64)
        )
        assert np.all(D.sum(axis=1) == int(r == 0) * den)
        assert np.all(E.sum(axis=1) == int(r == 0) * den)
        assert np.array_equal(U.sum(axis=1), W)
        assert np.array_equal(F.sum(axis=1), W)
        reps.append(r)
        R.update(double_check.collect(p, H, r, S, D, E, U, F))
        if r == 0:
            D0, E0, U0, F0 = D, E, U, F
            Y = np.array(
                [triple(0, 1, u) if (u - 1) % p in H else 0 for u in S], dtype=np.int64
            )[shift]
        if r == 1:
            # At a contact the sum block is positive definite, and the
            # difference block has exactly the constants as its kernel.
            # The strict Gram residuals in psd() certify these ranks.
            assert len(S) == (29 if p == 1801 else 65)
            assert np.any((U + F).sum(axis=1))
            assert not np.any((U - F).sum(axis=1))
            contact_rank = 2 * len(S) - 1

            def total(M):
                # Field endpoint pair (0,z) with z in H, middle vertices 1,v.
                # Scaling by b=1/z sends the labels to (0,b,1,bv).
                first = np.zeros(h, dtype=np.int64)
                for i, b in enumerate(S):
                    for j, d in enumerate(S):
                        first[index[d * inv[b] % p]] += M[i, j]
                return first[shift]

            Ds, Es, Us, Fs = map(total, (D, E, U, F))
            factor = int(2 / (gamma - 1))
            assert factor * (gamma - 1) == 2
            # Bound the largest eigenvalue of the triangle matrix on contrasts.
            gap = min(
                gap, psd(den * np.eye(h, dtype=np.int64) - factor * Y + 100000000)
            )
            test_count += 1
            X = den * np.eye(h, dtype=np.int64) - D0 - 2 * U0
            Y = Y - E0 - F0
            Z = Us + Fs - D0 - U0 - E0
            for M in (X, Y, Z):
                assert np.all(M.sum(axis=1) == 0)
            L = np.block([[X + 10000000, 2 * Y], [2 * Y, 2 * Z + 10000000]])
            for A in (
                Ds + 2 * Es - 2 * (U0 + F0),
                Ds - Es - 2 * U0 + F0,
                Us - Fs - D0 - U0 + E0,
                L,
            ):
                gap = min(gap, psd(A))
                test_count += 1
        tests = (D + 2 * E, D - E, U + F, U - F)
        if r == 0:
            # All opposing-vertex repeats factor exactly as for rays.
            assert np.all(D * h == den) and np.all(E * h == den)
            tests = tests[2:]
            test_count += 2
        for A in tests:
            gap = min(gap, psd(A))
            test_count += 1
    assert used == set(data)
    print(
        f"p={p}, real path rank at each contact = {contact_rank} (rays allow at most 2)"
    )
    gap = min(gap, double_check.both(p, H, reps, R))
    test_count += 2
    print(
        f"p={p}, {len(data)} word orbits, {test_count} integer PSD tests, minimum residual gap {gap}"
    )
    print(
        f"Triangle spectral bound and residual bound for total clique size <= {m} checked."
    )
    print(
        "All vertex endpoints, repeated-vertex identities and same-label residual families verified."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    for p in sys.argv[1:] or [1801]:
        verify(int(p))
