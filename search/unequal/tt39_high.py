"""A 39-edge pair has an exceptional pair between high rows on at least one side."""

import gzip
import json
import sys
from itertools import combinations as C
from itertools import product as P
from math import isqrt
from pathlib import Path

from column_dual import propose, verify
from one_defect import det, tails
from tt39_one import case, columns, newton

I = range(10)


def star(t, D, c):
    a = D - c
    b = a - 2 * c - t
    if min(a, b) < 0 or b + a + c > 9 or c and a > 3:
        return
    r = [-1] * a + [2] * c + [1] * b + [0] * (9 - a - b - c)
    m = 3 - t
    for chosen in C(range(9), m):
        if any(
            i + 1 in chosen and i not in chosen and r[i] == r[i + 1] for i in range(8)
        ):
            continue
        if t and any(r[i] == -1 for i in chosen):
            continue
        if any(r[i] == 2 and ((i in chosen) != bool(t)) for i in range(9)):
            continue
        pairs = m * (m - 1) // 2
        hits = 3 + D - t - (sum(1 + r[i] for i in chosen) if t else 0) - pairs
        if not 0 <= hits <= pairs:
            continue
        for A in C(range(pairs), hits):
            rr = [r[i] for i in chosen] + [r[i] for i in range(9) if i not in chosen]
            free = {
                (i, j): int(v in A) for v, (i, j) in enumerate(C(range(1, m + 1), 2))
            }
            yield rr, [t] + [1] * m + [0] * (9 - m), free


def patterns(t, D, c):
    for r, chi, fix in star(t, D, c):
        init = [0] + [
            1024 * (r[i - 1] + 2 + 4 * chi[i] + 8 * (i if chi[i] else 0))
            for i in range(1, 10)
        ]
        rem = [0] + [3 - r[i - 1] - chi[i] for i in range(1, 10)]
        for L in tails(rem, init, 1):
            if any(((L[j] >> i) & 1) != h for (i, j), h in fix.items()):
                continue
            if c:
                x = r.index(2) + 1
                if any(
                    ((L[max(x, i)] >> min(x, i)) & 1) != (r[i - 1] == 1)
                    for i in range(1, 10)
                    if r[i - 1] in [-1, 1]
                ):
                    continue
            yield case(r, chi, L, 0)


def rank9(A, chi):
    return not det(
        [[x - chi[i] * chi[j] for i, x in enumerate(row)] for j, row in enumerate(A)]
    )


def run(create=False):
    if not __debug__:
        raise ValueError("use ordinary assertions")
    file = Path(__file__).with_suffix(".json.gz")
    data = [] if create else json.loads(gzip.decompress(file.read_bytes()))
    n = 0
    for t, D, c in P(range(2), range(2, 5), range(2)):
        if not t and D > 3:
            continue
        total = sq = r9 = after = 0
        for A, chi in patterns(t, D, c):
            total += 1
            d = det([r[:] for r in A])
            if d < 0 or d != isqrt(d) ** 2:
                continue
            sq += 1
            if not rank9(A, chi):
                continue
            r9 += 1
            if not newton(A):
                continue
            after += 1
            cols = columns(A, chi, d)
            rows = [{j for j, cj in enumerate(cols) if i in cj} for i in I]
            if create:
                data.append(propose(rows, len(cols)))
            verify(rows, len(cols), data[n])
            n += 1
        print(t, D, c, total, sq, r9, after, flush=True)
    if n != len(data):
        raise ValueError("unused certificates")
    if create:
        file.write_bytes(
            gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    run("--generate" in sys.argv)
