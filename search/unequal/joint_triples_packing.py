"""Pack pairs of almost disjoint lists. See JOINT_TRIPLES_PACKING.md."""

from math import comb

from unequal import Form, total


def outside(p, c, masks):
    """Sum 10−90p on the complement of the indicated C cells."""
    n = sum(p.counts[2][k - 1] for k in masks)
    m = total(p.g[j][j] for j, (side, k) in enumerate(p.cells, 3) if side == 2 and k in masks)
    return 10 * (c - 9 - n) * p.r + 9 * m


def cells(p, masks):
    return total(
        10 * p.counts[2][k - 1] * p.r - 9 * p.g[j][j]
        for j, (side, k) in enumerate(p.cells, 3)
        if side == 2 and k in masks
    )


def parts(v, h, k, thresholds):
    """Build the base, linear and pair sums for all selected degree cutoffs."""
    a, b, c = v.context_sizes
    s = c - k - h
    if s < 1 or k < 1:
        raise ValueError((h, k))

    def empty():
        return [Form() for _ in range(5)]

    base = empty()
    linear = {q: empty() for q in thresholds}
    pairs = {q: empty() for q in thresholds}

    def add(rows, vals, mul):
        for row, val in zip(rows, vals, strict=True):
            row.add(val, mul)

    for p in v.rows(1):
        if not p.edges:
            continue
        if p.degree(1)[1] < k:
            raise ValueError("Requires the stated lower bound on B to C degrees")
        if p.degree()[1] != h or p.degree(1)[1] != k:
            continue
        x = cells(p, (1,))
        i = cells(p, (2,))
        z = 10 * p.r - 9 * p.g[2][2]
        add(base, [z, x + i, i, x + i, x], a * b)
    for p in v.rows(0):
        m = p.counts[1][2]
        if not m:
            continue
        u, w, r = p.counts[2]
        j = p.cell(1, 3)
        z = 10 * m * p.r - 9 * p.g[j][j]
        dx, dy = p.degree()[0], p.degree(1)[0]
        if u + r == h and w == s and r <= 1:
            vals = [
                z,
                m * outside(p, c, (2,)),
                m * outside(p, c, (1, 2, 3)),
                m * outside(p, c, (2, 3)),
                m * cells(p, (1,)),
            ]
            for q in thresholds:
                if dy <= q:
                    add(linear[q], vals, a * (a - 1))
        if r == s and u <= 1 and w <= 1:
            rem = m * outside(p, c, (1, 2, 3))
            vals = [z, m * outside(p, c, (3,)), rem, rem, rem]
            for q in thresholds:
                if max(dx, dy) <= q:
                    add(pairs[q], vals, comb(a, 2))
    return base, linear, pairs


def rows(v, h, k, thresholds):
    base, linear, pairs = parts(v, h, k, thresholds)
    for q in thresholds:
        for j in (1, 2):
            for i, (a, b, c) in enumerate(zip(base, linear[q], pairs[q], strict=True)):
                yield (q, j, i), c + comb(j + 1, 2) * a - j * b


def apply(s):
    """Require distinct A-to-C lists, min B-to-C degree three, and C of size ten."""
    for o, v in sorted(s.views.items()):
        if o[2] != 10:
            continue
        limits = tuple(sorted({p.degree()[0] for p in v.rows(0)}))
        for h in (4, 5):
            if not any(p.degree()[1] == h for p in v.rows(0)):
                continue
            s.pos.extend(row for _, row in rows(v, h, 3, limits))
