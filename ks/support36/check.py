"""Integer certificates for six specified bases through a root with support at most three."""

from itertools import permutations, combinations_with_replacement, product
from pathlib import Path
import gzip
import json


def case_name(labels):
    return "".join(str(i) for i in labels)


def cases():
    ps = [
        [sum((a >> j & 1) << e[j] for j in range(3)) for a in range(8)]
        for e in permutations(range(3))
    ]
    for v in combinations_with_replacement(range(1, 8), 6):
        if any(tuple(sorted(p[a] for a in v)) < v for p in ps):
            continue
        yield v


def system(labels):
    masks = sorted(set(labels))
    counts = [labels.count(t) for t in masks]
    types = [
        (u, m)
        for u in range(1, 8)
        for m in product(
            *(range(1 + k) if u & t == u else [0] for k, t in zip(counts, masks))
        )
    ]
    n = len(types)

    def forbidden(a, b):
        s, m = a
        t, d = b
        available = s & t
        for i, mask in enumerate(masks):
            used = m[i] + d[i]
            if used > counts[i]:
                return True
            if used < counts[i]:
                available &= ~mask
        return bool(available)

    zero = [[forbidden(a, b) for b in types] for a in types]
    if any(zero[i][j] != zero[j][i] for i in range(n) for j in range(i)):
        raise ValueError("asymmetric edge test")

    index = {}

    def var(key):
        return index.setdefault(key, len(index))

    p = [var(("p", i)) for i in range(n)]
    z = [var(("z", j)) for j in range(3)]

    def X(i, j):
        return var(("X", min(i, j), max(i, j)))

    def Y(i, j):
        return var(("Y", i, j))

    # Each equation is a list of (variable, coefficient) pairs and a right side.
    eq = []
    eq.append(([(v, 1) for v in z], 1))
    eq.append(([(v, 1) for v in p], 1))
    for i, (s, _) in enumerate(types):
        row = [(X(i, j), 1) for j in range(n) if not zero[i][j]]
        eq.append((row + [(p[i], -1)], 0))
        row = [(Y(i, j), 1) for j in range(3) if s >> j & 1]
        eq.append((row + [(p[i], -1)], 0))
    for j in range(3):
        row = [(Y(i, j), 1) for i, (s, _) in enumerate(types) if s >> j & 1]
        eq.append((row + [(z[j], -1)], 0))

    # Dot each constraint with every C type, then with the three q vectors.
    if case_name(labels) in ["133557", "133577", "337777", "377777"]:
        for k, t in enumerate(masks):
            for h in range(1, counts[k] + 1):
                other = counts[k] + 1 - h
                for i, (s, m) in enumerate(types):
                    row = [(p[i], 1)] if m[k] >= h else []
                    row += [
                        (X(i, j), 1)
                        for j, (_, d) in enumerate(types)
                        if d[k] >= other and not zero[i][j]
                    ]
                    row += [(Y(i, j), -1) for j in range(3) if (s & t) >> j & 1]
                    eq.append((row, 0))
                for j in range(3):
                    row = [
                        (Y(i, j), int(m[k] >= h) + int(m[k] >= other))
                        for i, (s, m) in enumerate(types)
                        if s >> j & 1
                    ]
                    if t >> j & 1:
                        row.append((z[j], -1))
                    eq.append((row, 0))

    else:
        for k, t in enumerate(masks):
            for i, (s, m) in enumerate(types):
                row = [(p[i], m[k])]
                row += [
                    (X(i, j), d[k])
                    for j, (_, d) in enumerate(types)
                    if d[k] and not zero[i][j]
                ]
                row += [(Y(i, j), -counts[k]) for j in range(3) if (s & t) >> j & 1]
                eq.append((row, 0))
            for j in range(3):
                row = [
                    (Y(i, j), 2 * m[k]) for i, (s, m) in enumerate(types) if s >> j & 1
                ]
                if t >> j & 1:
                    row.append((z[j], -counts[k]))
                eq.append((row, 0))

    # Lower triangles of diag(p)-X and [[2diag(p)+2X, 2Y], [2Y^t, diag(z)]].
    minus, plus = {}, {}
    for i, (s, _) in enumerate(types):
        for j in range(i + 1):
            if not zero[i][j]:
                minus[i, j] = [(X(i, j), -1)]
                plus[i, j] = [(X(i, j), 2)]
        minus.setdefault((i, i), []).append((p[i], 1))
        plus.setdefault((i, i), []).append((p[i], 2))
        for j in range(3):
            if s >> j & 1:
                plus[n + j, i] = [(Y(i, j), 2)]
    for j in range(3):
        plus[n + j, n + j] = [(z[j], 1)]
    blocks = [(n, minus), (n + 3, plus)]
    return n, len(index), eq, blocks


def check(labels, certificate):
    """Test that the right side plus the absolute coefficient sum is negative."""
    n, nvars, eq, blocks = system(labels)
    linear, factors = certificate
    if len(eq) != len(linear) or len(blocks) != len(factors):
        raise ValueError("wrong certificate size")
    if not all(type(v) is int for v in linear):
        raise ValueError("noninteger coefficients")

    rhs = 0
    residual = [0] * nvars
    for (row, b), v in zip(eq, linear):
        rhs += v * b
        for j, c in row:
            residual[j] += v * c
    for (size, block), F in zip(blocks, factors):
        if len(F) != size or any(len(r) != size for r in F):
            raise ValueError("wrong matrix size")
        if any(type(v) is not int for r in F for v in r):
            raise ValueError("noninteger matrix")
        for (i, j), terms in block.items():
            w = sum(a * b for a, b in zip(F[i], F[j]))
            if i != j:
                w *= 2
            for k, c in terms:
                residual[k] -= w * c

    err = sum(abs(r) for r in residual)
    if rhs + err >= 0:
        raise ValueError((labels, rhs, err))
    return n, rhs, err


if __name__ == "__main__":
    labels = list(cases())
    if len(labels) != 196:
        raise ValueError("unexpected label count")
    for case in labels:
        name = case_name(case)
        if name in ["135777", "357777"]:
            continue
        with gzip.open(Path(__file__).with_name(name + ".json.gz"), "rt") as f:
            print(name, *check(case, json.load(f)), flush=True)
