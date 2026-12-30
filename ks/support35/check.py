"""Integer certificates for five specified bases through a root with support at most three."""

from itertools import permutations, combinations_with_replacement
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
    for v in combinations_with_replacement(range(1, 8), 5):
        if any(tuple(sorted(p[a] for a in v)) < v for p in ps):
            continue
        yield v


def event_types(labels):
    for s in range(1, 8):
        for m in range(1 << len(labels)):
            if any(m >> i & 1 and t & s != s for i, t in enumerate(labels)):
                continue
            yield s, m


def forbidden(a, b, labels):
    s, m = a
    t, n = b
    if m & n:  # common membership in an orthogonal set
        return True
    available = s & t
    for j, u in enumerate(labels):
        if not ((m | n) >> j & 1):  # neither type hits slot j
            available &= ~u
    return bool(available)  # a nonorthogonal pair would give a colouring


def system(labels):
    """Return the scalar equations and two linear matrix expressions in the note."""
    types = list(event_types(labels))
    n = len(types)
    zero = [[forbidden(a, b, labels) for b in types] for a in types]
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
    for k, t in enumerate(labels):
        for i, (s, m) in enumerate(types):
            row = [(p[i], 1)] if m >> k & 1 else []
            row += [
                (X(i, j), 1)
                for j, (_, d) in enumerate(types)
                if d >> k & 1 and not zero[i][j]
            ]
            row += [(Y(i, j), -1) for j in range(3) if (s & t) >> j & 1]
            eq.append((row, 0))
        for j in range(3):
            row = [
                (Y(i, j), 2 * ((m >> k) & 1))
                for i, (s, m) in enumerate(types)
                if s >> j & 1
            ]
            if t >> j & 1:
                row.append((z[j], -1))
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
    if len(labels) != 103:
        raise ValueError("unexpected label count")
    for case in labels:
        name = case_name(case)
        with gzip.open(Path(__file__).with_name(name + ".json.gz"), "rt") as f:
            print(name, *check(case, json.load(f)), flush=True)
