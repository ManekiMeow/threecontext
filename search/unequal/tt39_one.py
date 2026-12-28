"""A single exceptional pair is impossible in the one-low pattern."""

import gzip
import json
import sys
from itertools import combinations as C
from itertools import product as P
from math import isqrt
from pathlib import Path

from column_dual import propose, verify
from final_defects import mul
from one_defect import det, minor, tails

I = range(10)


def gs(t, e):
    # e=-1,2 special high pair at 1,2. Otherwise the low row and row 1 are disjoint.
    r = [0] * 9 if e else [-1] + ([1] if not t else []) + [0] * (7 + t)
    special = 2 if e or not t else 1
    for hx in P(range(2), repeat=special):
        if t and hx[0] and not e:
            continue
        if e and hx[1] > hx[0]:
            continue
        if e == -1 and sum(hx) > 1:
            continue
        n = 3 - t - sum(hx)
        chi = [t] + list(hx) + [1] * n + [0] * (9 - n - special)
        d = [0] + [3 - r[i - 1] - chi[i] - (e if i <= 2 else 0) for i in range(1, 10)]
        if min(d) < 0:
            continue
        # Arrange contacts to 1,2 first for exceptional HH.
        if e:
            m, p = d[1:3]
            for a in range(min(m, p) + 1):
                for b in range(m - a + 1):
                    for c in range(p - a + 1):
                        z = n - a - b - c
                        if z < 0:
                            continue
                        for q in range(min(m - a - b, p - a - c) + 1):
                            seq = (
                                [3] * a
                                + [1] * b
                                + [2] * c
                                + [0] * z
                                + [3] * q
                                + [1] * (m - a - b - q)
                                + [2] * (p - a - c - q)
                            )
                            if len(seq) > 7:
                                continue
                            seq += [0] * (7 - len(seq))
                            initial = [0] * 3 + [
                                2 * x + 1024 * chi[i] for i, x in enumerate(seq, 3)
                            ]
                            rem = [0] * 3 + [
                                d[i] - x.bit_count() for i, x in enumerate(seq, 3)
                            ]
                            if min(rem) < 0:
                                continue
                            for L in tails(rem, initial, 3):
                                yield case(r, chi, L, e)
        else:
            initial = [0] + [1024 * (r[i - 1] + 2 + 4 * chi[i]) for i in range(1, 10)]
            for L in tails(d, initial, 1):
                yield case(r, chi, L, e)


def case(r, chi, L, e):
    A = [[(3 if i == 0 else 4) * (i == j) for j in I] for i in I]
    for i, j in C(I, 2):
        a = r[j - 1] if i == 0 else e if (i, j) == (1, 2) and e else (L[j] >> i) & 1
        A[i][j] = A[j][i] = a + 1
    assert [4 * A[i][i] - sum(A[i]) for i in I] == chi
    return A, chi


def newton(L, steps=4):
    N = [[2 * L[i][j] - 3 + (i == 0) + (j == 0) for j in I] for i in I]
    if det([[2 * x + (i == j) for i, x in enumerate(r)] for j, r in enumerate(N)]) <= 0:
        return False
    A = B = [[int(i == j) for j in I] for i in I]
    for _ in range(steps):
        U, V, W = mul(A, A), mul(N, mul(B, B)), mul(A, B)
        A = [[2 * x + y for x, y in zip(a, b)] for a, b in zip(U, V)]
        B = [[4 * x for x in row] for row in W]
    z = det([row[:] for row in B])
    if z <= 0:
        return False
    x = [det(B[:i] + [A[i]] + B[i + 1 :]) for i in I]
    return 2 * (sum(x) - min(x)) >= 27 * z


def columns(A, chi, d):
    assert d > 0
    K = [[(-1) ** (i + j) * det(minor(A, i, j)) for i in I] for j in I]
    low = tuple(i for i in I if chi[i])

    def dot(U, V):
        return sum(K[i][j] for i in U for j in V)

    return [low] + [U for U in C(I, 4) if not dot(U, low) and dot(U, U) == d]


def run(create=False):
    if not __debug__:
        raise ValueError("ordinary assertions required")
    f = Path(__file__).with_suffix(".json.gz")
    data = [] if create else json.loads(gzip.decompress(f.read_bytes()))
    n = 0
    for t, e in [(1, 0), (0, 0), (0, -1), (0, 2)]:
        total = squares = passed = count = 0
        for A, chi in gs(t, e):
            total += 1
            d = det([row[:] for row in A])
            if d < 0 or d != isqrt(d) ** 2:
                continue
            squares += 1
            if det(
                [
                    [x - chi[i] * chi[j] for i, x in enumerate(row)]
                    for j, row in enumerate(A)
                ]
            ):
                continue
            passed += 1
            if not newton(A):
                continue
            cols = columns(A, chi, d)
            rows = [{j for j, c in enumerate(cols) if i in c} for i in I]
            if create:
                data.append(propose(rows, len(cols)))
            verify(rows, len(cols), data[n])
            n += 1
            count += 1
        print(t, e, total, squares, passed, count, flush=True)
    if n != len(data):
        raise ValueError("unused certificates")
    if create:
        f.write_bytes(
            gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    run("--generate" in sys.argv)
