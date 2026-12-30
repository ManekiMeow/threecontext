"""Verify the final support-three case in dimension nine using integer arithmetic."""

import gzip
import json
from itertools import product
from pathlib import Path

LABELS = (3, 3, 3, 5, 5, 5, 1, 7, 7, 7)


def event_types(labels):
    # For each repeated label, memberships on C are suffixes.
    # On D they are prefixes of the same length.
    tags = sorted(set(labels))
    positions = [[j for j, t in enumerate(labels) if t == tag] for tag in tags]
    for support in range(1, 8):
        choices = [
            range(len(js) + 1) if support & tag == support else (0,)
            for js, tag in zip(positions, tags)
        ]
        for counts in product(*choices):
            cmask = sum(
                1 << j for js, n in zip(positions, counts) for j in js[len(js) - n :]
            )
            dmask = sum(1 << j for js, n in zip(positions, counts) for j in js[:n])
            yield support, cmask, dmask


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
    base = list(event_types(labels))
    # Bits 7,8,9 are the full-label slots. A C type in all three
    # belongs to C_1 and has no pair-label memberships (bits 0 to 5).
    C = [(s, m) for s, m, _ in base if (m >> 7).bit_count() != 3 or not (m & 63)]
    D = [(s, m) for s, _, m in base]
    u, v = len(C), len(D)
    n = u + v
    zero = [[forbidden(c, d, labels) for d in D] for c in C]
    index = {}

    def var(key):
        return index.setdefault(key, len(index))

    p = [var(("p", i)) for i in range(n)]
    z = [var(("z", i)) for i in range(3)]

    def X(i, j):
        return var(("X", i, j))

    def Y(i, j):
        return var(("Y", i, j))

    eq = [([(x, 1) for x in z], 1)]
    for left, off, other in [(C, 0, D), (D, u, C)]:
        for i, (s, m) in enumerate(left):
            if off == 0:
                good = [(j, X(i, j)) for j in range(v) if not zero[i][j]]
            else:
                good = [(j, X(j, i)) for j in range(u) if not zero[j][i]]
            # The other cover and the three small-support vectors both sum to w.
            eq.append(([(x, 1) for j, x in good] + [(p[off + i], -1)], 0))
            eq.append(
                (
                    [(Y(off + i, k), 1) for k in range(3) if s >> k & 1]
                    + [(p[off + i], -1)],
                    0,
                )
            )
            # Each slot equation against this type.
            for k, t in enumerate(labels):
                terms = [(x, 1) for j, x in good if other[j][1] >> k & 1]
                if m >> k & 1:
                    terms.append((p[off + i], 1))
                eq.append(
                    (
                        terms
                        + [(Y(off + i, j), -1) for j in range(3) if (s & t) >> j & 1],
                        0,
                    )
                )
        for j in range(3):
            eq.append(
                (
                    [(Y(off + i, j), 1) for i, (s, _) in enumerate(left) if s >> j & 1]
                    + [(z[j], -1)],
                    0,
                )
            )
    # Each slot equation against the three q_j.
    for k, t in enumerate(labels):
        for j in range(3):
            terms = [
                (Y(i, j), 1)
                for i, (s, m) in enumerate(C + D)
                if (s >> j & 1) and (m >> k & 1)
            ]
            if t >> j & 1:
                terms.append((z[j], -1))
            eq.append((terms, 0))

    # Lower triangle of the real Gram matrix on C types, D types and q_j.
    P = {}
    for i, (s, m) in enumerate(C + D):
        P[i, i] = [(p[i], 1)]
        for j in range(3):
            if s >> j & 1:
                P[n + j, i] = [(Y(i, j), 1)]
    for i in range(u):
        for j in range(v):
            if not zero[i][j]:
                P[u + j, i] = [(X(i, j), 1)]
    for j in range(3):
        P[n + j, n + j] = [(z[j], 1)]
    return n, len(index), eq, [(n + 3, P)]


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
    path = Path(__file__).with_name("endpoint.json.gz")
    with gzip.open(path, "rt") as f:
        print(*check(LABELS, json.load(f)))
