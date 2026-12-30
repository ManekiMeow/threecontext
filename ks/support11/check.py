"""Exact check for a three-coordinate transition in dimensions at most eleven."""

import gzip
import json
from itertools import product
from pathlib import Path


def cases():
    for i in (2, 3):
        yield f"exclude_{i}"
        yield f"exclusive_{i}"
    yield "single"
    yield "pure"
    yield "side"
    yield (3, 5, 7, 7, 7, 7)
    yield (3, 5, 1, 7, 7, 7, 7)
    # The three positive rays of the small context are bits 1, 2, 4.
    for pairs in ((3,), (3, 5), (3, 5, 6)):
        if len(pairs) == 3:
            singles = [(), (1,), (1, 2), (1, 2, 4)]
        elif len(pairs) == 1:  # bits 1 and 2 can be interchanged
            singles = [a + b for a in ((), (1,), (1, 2)) for b in ((), (4,))]
        else:  # bits 2 and 4 can be interchanged
            singles = [a + b for a in ((), (2,), (2, 4)) for b in ((), (1,))]
        for one in singles:
            prefix = tuple(sorted(pairs * 4)) + one
            yield prefix + (7, 7)


def case_name(labels):
    return labels if isinstance(labels, str) else "".join(map(str, labels))


def event_types(labels, symmetric=True):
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
            # For the symmetric five-position cases only, each ray at the
            # first C or last D position with a pair membership sees only b_1.
            if (
                symmetric
                and labels.count(7) == 4
                and counts[-1] == 4
                and cmask & 3
                and support != 1
            ):
                continue
            yield support, cmask, dmask


def forbidden(a, b, labels):
    s, m, _ = a
    t, _, n = b
    if m & n:  # common membership in an orthogonal set
        return True
    available = s & t
    for j, u in enumerate(labels):
        if not ((m | n) >> j & 1):  # neither type hits slot j
            available &= ~u
    return bool(available)  # a nonorthogonal pair would give a colouring


def endpoint_system(case):
    if case.startswith(("exclude_", "exclusive_")):
        labels = (3, 5, 1, 7, 7, 7)
    elif case == "single":
        labels = (3, 5, 7, 7, 7, 7)
    elif case in ("pure", "side"):
        labels = (3, 5, 1, 7, 7, 7, 7)
    else:
        raise ValueError(case)
    base = list(event_types(labels, False))

    def allowed(s, m, d):
        # The final slots are the successive cuts through the full chain.
        k = labels.count(7)
        offset = len(labels) - k
        count = (m >> offset).bit_count()
        pos = count + 1 if d else k + 1 - count

        if k == 3:
            if d or pos != int(case[-1]):
                return True
            if case.startswith("exclude_"):
                return (m & 3) != 1
            return (m & 3) in (1, 2)

        if pos == 1 and not d:
            return (m & ((1 << offset) - 1)) == 0
        if case == "single":
            return True
        if pos == 1:
            return not (m & 3) or s == 1
        if pos != 2:
            return True
        if case == "pure":
            return not (m & 1) or s == 1
        return bool(m & 2) != d

    C = [(s, m) for s, m, _ in base if allowed(s, m, False)]
    D = [(s, m) for s, _, m in base if allowed(s, m, True)]
    u, v = len(C), len(D)
    n = u + v
    zero = [[forbidden((*c, 0), (d[0], 0, d[1]), labels) for d in D] for c in C]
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


def system(labels):
    if isinstance(labels, str):
        return endpoint_system(labels)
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
    for i, (s, _, _) in enumerate(types):
        row = [(X(i, j), 1) for j in range(n) if not zero[i][j]]
        eq.append((row + [(p[i], -1)], 0))
        row = [(Y(i, j), 1) for j in range(3) if s >> j & 1]
        eq.append((row + [(p[i], -1)], 0))
    for j in range(3):
        row = [(Y(i, j), 1) for i, (s, _, _) in enumerate(types) if s >> j & 1]
        eq.append((row + [(z[j], -1)], 0))

    # Dot each constraint with every C type, then with the three q vectors.
    for k, t in enumerate(labels):
        for i, (s, m, _) in enumerate(types):
            row = [(p[i], 1)] if m >> k & 1 else []
            row += [
                (X(i, j), 1)
                for j, (_, _, d) in enumerate(types)
                if d >> k & 1 and not zero[i][j]
            ]
            row += [(Y(i, j), -1) for j in range(3) if (s & t) >> j & 1]
            eq.append((row, 0))
        for j in range(3):
            row = [
                (Y(i, j), ((m >> k) & 1) + ((d >> k) & 1))
                for i, (s, m, d) in enumerate(types)
                if s >> j & 1
            ]
            if t >> j & 1:
                row.append((z[j], -1))
            eq.append((row, 0))

    # Lower triangles of diag(p)-X and [[2diag(p)+2X, 2Y], [2Y^t, diag(z)]].
    minus, plus = {}, {}
    for i, (s, _, _) in enumerate(types):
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
    return n, len(index), eq, [(n, minus), (n + 3, plus)]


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
    folder = Path(__file__).parent
    for labels in cases():
        name = case_name(labels)
        with gzip.open(folder / (name + ".json.gz"), "rt") as f:
            print(name, *check(labels, json.load(f)), flush=True)
