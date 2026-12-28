"""Subtract the exact mean of each projected list over the root events.

See JOINT_LIST_VARIANCE.md. Use after joint_incidence. No extra variables.
"""

from joint_spectral import degrees, root
from unequal import Form, total


def correction(s, o):
    """100 Gram of (I-A) times the two sums of lists, by reversed degrees."""
    a, b, c = o
    out = [[Form(), Form()], [Form(), Form()]]
    for j, (n, m) in enumerate(((b, c), (c, b))):
        order = n, a, m
        v = s.views[order]
        for d in degrees(v):
            out[j][j].add(root(s, order, d, "t") - root(s, order, d, "w"), 10 * n * d[0] ** 2)
        for p in v.rows(0):
            weight = n * (n - 1) * p.degree()[0] * p.degree(1)[0]
            out[j][j].add(p.inner([2], p.proj(0, 1)), -10 * weight)

    for p in s.views[b, c, a].rows(1):
        weight = b * c * p.degree()[1] * p.degree(1)[1]
        out[0][1].add(p.g[1][2] - p.inner([2], p.proj(0, 2)), 10 * weight)
    out[1][0] = out[0][1]
    return out


def matrix(s, o):
    """Averaged sum of the Grams of all unordered differences."""
    delta = correction(s, o)
    parts = [s.incidence_parts[o, d] for d in degrees(s.views[o])]
    indices = (1, 2, 3, 4, 7, 8)

    def entry(i, j):
        z = o[0] ** 2 * total(T[i][j] - A[i][j] for T, A, _ in parts)
        return z - delta[i - 1][j - 1] if max(i, j) <= 2 else z

    return [[entry(i, j) for j in indices] for i in indices]


def direction(block):
    """Include this rank-one test explicitly for the scalar fitting step."""
    weights = (3, 3, 2, 2, 2, 2)
    return total(
        weights[i] * weights[j] * x for i, row in enumerate(block) for j, x in enumerate(row)
    )


def apply(s):
    old = len(s.ids)
    out = {}
    for o in sorted(s.views):
        if o[1] <= o[2]:
            block = out[o] = matrix(s, o)
            s.blocks.append(block)
            s.pos.append(direction(block))
    if old != len(s.ids):
        raise ValueError("Missing spectral or incidence data")
    return out


def cross_terms(s, o):
    """The two list totals paired with each transfer class after removing A."""
    from collections import defaultdict
    from joint_quotient import cross
    from joint_spectral import pair

    groups = {order: degrees(v) for order, v in s.views.items()}
    terms = defaultdict(Form)
    a, b, c = o
    for j, (n, m) in enumerate(((b, c), (c, b))):
        order = a, n, m
        for p in s.views[order].rows(1):
            d = p.degree() if j == 0 else p.degree()[::-1]
            mult = a * n * (p.degree(1)[0] - 3)
            r = pair(s, order, p, "product")
            terms[j, d, j].add(10 * p.g[1][2] - r, mult)
            terms[j, d, 1 - j].add(10 * p.inner([2], p.proj(0, 2)) - r, mult)
        for (h, y), (ab, ac, _) in cross(s, "full", order, groups).items():
            d = h if j == 0 else h[::-1]
            terms[j, d, j].add(ab, 3 - y[0])
            terms[j, d, 1 - j].add(ac, 3 - y[0])
    return terms


def stratified(s, o):
    """Split Bf_i and Cf_i by root degree. Center only the first two columns."""
    fixed = (1, 2, 7, 8)
    base = matrix(s, o)
    keep = (0, 1, 4, 5)
    block = [[base[i][j] for j in keep] for i in keep]
    terms = cross_terms(s, o)
    a = o[0]
    for d in degrees(s.views[o]):
        T, A, _ = s.incidence_parts[o, d]
        for k in (0, 1):
            i = k + 3
            line = [a * a * (T[i][j] - A[i][j]) for j in fixed]
            for j in (0, 1):
                line[j] = line[j] - terms[j, d, k]
            line.extend(Form() for _ in range(len(block) - 4 - k))
            line.extend(a * a * (T[i][j] - A[i][j]) for j in range(3, i + 1))
            for row, x in zip(block, line[:-1], strict=True):
                row.append(x)
            block.append(line)
    return block


def split(s):
    old = len(s.ids)
    out = {}
    for o in sorted(s.views):
        if o[1] <= o[2]:
            block = out[o] = stratified(s, o)
            s.blocks.append(block)
            weights = [3, 3, 2, 2]
            for h, k in degrees(s.views[o]):
                weights.extend((20 - 3 * h - 2 * k, 20 - 2 * h - 3 * k))
            s.pos.append(
                total(
                    weights[i] * weights[j] * x
                    for i, row in enumerate(block)
                    for j, x in enumerate(row)
                )
            )
    if old != len(s.ids):
        raise ValueError("Install full quotient and incidence data first")
    return out
