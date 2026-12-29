"""Weighted transfer tests using only the two-root data and incidence.

No mixed class products and no new variables. See JOINT_LIST_BALANCE.md.
"""
from joint_spectral import degrees, pair
from joint_list_means import own
from unequal import Form, total


def matrix(s, o, k=3):
    """Return k times the centered list Gram plus one Gram of totals."""
    if type(k) is not int or k < 1:
        raise ValueError("A positive integer weight is required")
    a, b, c = o
    R = [[Form() for _ in range(14)] for _ in range(14)]

    # Incidence columns at one root. The final four only enter the total.
    fields = (1, 2, 7, 8, 3, 4, 3, 4, 3, 4)
    for d in degrees(s.views[o]):
        T, A, _ = s.incidence_parts[o, d]
        weights = (1,) * 6 + (d[0] - 4,) * 2 + (d[1] - 4,) * 2
        for i, u in enumerate(fields):
            for j in range(i, len(fields)):
                v = fields[j]
                w = k * a * a * weights[i] * weights[j]
                if w:
                    R[i][j].add(T[u][v] - A[u][v], w)

    # - (k+1) G(PY) + G(Y), where P=I-A.
    for i, order in enumerate(((b, a, c), (c, a, b))):
        for d, e, M in own(s, order):
            w = (d[0] - 4) * (e[0] - 4)
            if w:
                R[i][i].add(M[1][1], (k + 1) * w)
                R[i][i].add(M[0][0], -k * w)
                R[i][12 + i].add(M[1][1], -w)
                R[12 + i][12 + i].add(M[0][0], w)
    order = b, c, a
    for p in s.views[order].rows(1):
        w = b * c * (p.degree()[1] - 4) * (p.degree(1)[1] - 4)
        if w:
            z = pair(s, order, p, "product")
            R[0][1].add(10 * p.inner([2], p.proj(0, 2)) - z, (k + 1) * w)
            R[0][1].add(10 * p.g[1][2] - z, -k * w)
            R[0][13].add(10 * p.inner([2], p.proj(0, 2)) - z, -w)
            R[12][13].add(10 * p.g[1][2] - z, w)
    R[1][12] = R[0][13]

    # Each entry records which degree weight and which target to use.
    columns = ((0, 1), (0, 2), (1, 1), (1, 2), (0, 0), (1, 0))
    for d, e, M in own(s, o):
        for i, (h, u) in enumerate(columns):
            for j in range(i, len(columns)):
                l, v = columns[j]
                w = k * k * (d[h] - 4) * (e[l] - 4)
                if w:
                    R[6 + i][6 + j].add(M[u][v], w)

    # The lists themselves use no additional projection. Pairing with
    # a transfer to the list's own context removes that transfer.
    for i, order in enumerate(((a, b, c), (a, c, b))):
        for p in s.views[order].rows(1):
            d = p.degree() if i == 0 else p.degree()[::-1]
            w = -k * a * order[1] * (p.degree(1)[0] - 4)
            if w:
                z = pair(s, order, p, "product")
                ordinary = 10 * p.g[1][2] - z
                other = 10 * p.inner([2], p.proj(0, 2)) - z
                for j, (h, u) in enumerate(columns):
                    if d[h] != 4:
                        term = other if u == 2 - i else ordinary
                        R[i][6 + j].add(term, w * (d[h] - 4))
                        R[6 + j][12 + i].add(term, -w * (d[h] - 4))
    for i in range(len(R)):
        for j in range(i):
            R[i][j] = R[j][i]
    return R


def direction(M):
    coeff = (3, 3, 2, 2, 0, 0, -3, -2, -2, -3, 1, 1, 0, 0)
    return total(
        (coeff[i] * coeff[j]) * x for i, line in enumerate(M)
        for j, x in enumerate(line) if coeff[i] and coeff[j]
    )


def apply(s):
    old = len(s.ids)
    out = {}
    for o in sorted(s.views):
        if o[1] <= o[2]:
            M = out[o] = matrix(s, o)
            s.blocks.append(M)
            s.pos.append(direction(M))
    if old != len(s.ids):
        raise ValueError("Missing prior incidence or pair coordinates")
    return out
