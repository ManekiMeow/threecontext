"""Exact check of the short-support gap via the existing 65 certificates."""

from fractions import Fraction
from itertools import permutations
from pathlib import Path
import gzip
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check


def stabilizer(labels):
    def act(p, mask):
        return sum(1 << x for j, x in enumerate(p) if mask & (1 << j))

    for p in permutations(range(4)):
        for r in permutations(range(3)):
            if any(act(p, m) != labels[r[j]] for j, m in enumerate(labels)):
                continue
            for b, c in [(4, 12), (12, 4)]:
                probes = list(p) + [off + act(r, m) for off in (b, c) for m in range(8)]
                yield r, probes


def vectors(labels, l):
    """Integer basis for the twenty coefficients of a missed row projection."""
    free_q = [i for i in range(4) if (labels[l] >> i) & 1]
    a, b = [1 << j for j in range(3) if j != l]
    free = free_q[1:] + [4 + a, 4 + b, 4 + a + b, 12 + a + b]
    for k in free:
        v = [0] * 20
        v[k] = 1
        v[free_q[0]] = -sum(v[:4])
        for j in range(3):
            if j != l:
                t = 1 << j
                v[12 + t] = (
                    sum(v[i] for i in range(4) if (labels[j] >> i) & 1)
                    - v[4 + t]
                    - v[4 + a + b]
                    - v[12 + a + b]
                )
        v[4] = -sum(v[5:12])
        v[12] = -sum(v[13:])
        yield v


def positive_index(M):
    """Count positive directions by symmetric elimination with exact pivots."""
    count = 0
    while M:
        d = M[0][0]
        if d == 0:
            raise ValueError("zero pivot")
        count += int(d > 0)
        M = [
            [M[i][j] - Fraction(M[0][i], d) * M[0][j] for j in range(1, len(M))]
            for i in range(1, len(M))
        ]
    return count


def verify(labels, cert):
    tags = []
    _, rhs, err = check.check(labels, cert, tags)
    perms = list(stabilizer(labels))
    matrices = [[[0] * 20 for _ in range(20)] for _ in range(3)]
    y = cert[0]
    for slot, coeff in zip(tags, y):
        if slot is not None:
            l, i, j = slot
            for r, v in perms:
                K = matrices[r[l]]
                K[v[i]][v[j]] -= coeff
                K[v[j]][v[i]] -= coeff
    out = []
    for l, K in enumerate(matrices):
        # Twice the stabilizer order times the dual error matrix.
        # Subtract one tenth of the residual margin before taking inertia.
        for i in range(20):
            for j in range(20):
                K[i][j] *= 10
            K[i][i] -= 2 * len(perms) * (-rhs - err)
        cols = list(vectors(labels, l))
        M = [
            [
                sum(x[i] * K[i][j] * z[j] for i in range(20) for j in range(20))
                for z in cols
            ]
            for x in cols
        ]
        out.append(positive_index(M))
    if sum(out) > 9:
        raise ValueError((labels, out))
    return out


if __name__ == "__main__":
    if len(list(check.cases())) != 65:
        raise ValueError("unexpected label count")
    for labels in check.cases():
        name = check.case_name(labels)
        with gzip.open(Path(__file__).with_name(name + ".json.gz"), "rt") as f:
            indices = verify(labels, json.load(f))
        print(name, sum(indices), *indices, flush=True)
