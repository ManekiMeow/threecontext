"""Frame bound after subtracting the means of both lists.

Requires the incidence tables and full degree quotient. No new coordinates.
"""
from joint_spectral import bounds, degrees, pair, root
from unequal import Form, total
from joint_quotient import cross
from review_joint_total import blocks as rooted


def products(s, o):
    """Gram blocks of (I-J)W_B, (C-J)W_B and their counterparts for C.

    W_B is the sum of all B-lists. The degree shift three does not
    affect any centered quantity. All entries use scale 100.
    """
    a, b, c = o
    out = [[Form() for _ in range(4)] for _ in range(4)]
    for i, order in enumerate(((b, c, a), (c, b, a))):
        n = order[0]
        u, v = out[i][i], out[i + 2][i + 2]
        for d in degrees(s.views[order]):
            weight = n * (d[1] - 3) ** 2
            y = root(s, order, d, "second")
            u.add(10 * root(s, order, d, "t") - y, weight)
            v.add(10 * root(s, order, d, "w") - y, weight)
        for p in s.views[order].rows(0):
            weight = n * (n - 1) * (p.degree()[1] - 3) * (p.degree(1)[1] - 3)
            if weight:
                y = pair(s, order, p, "product")
                u.add(y, -weight)
                v.add(10 * p.inner([2], p.proj(0, 1)) - y, weight)
        out[i][i + 2] = v

    order = b, c, a
    for p in s.views[order].rows(1):
        weight = b * c * (p.degree()[1] - 3) * (p.degree(1)[1] - 3)
        if weight:
            out[0][1].add(10 * p.g[1][2] - pair(s, order, p, "product"), weight)
    out[0][3] = out[1][2] = out[0][1]
    groups = {order: degrees(v) for order, v in s.views.items()}
    for (d, e), (uv, _, _) in cross(s, "full", order, groups).items():
        out[2][3].add(uv, (d[1] - 3) * (e[1] - 3))
    for j in range(4):
        for i in range(j):
            out[j][i] = out[i][j]
    return out


def matrix(s, o):
    """Centered frame plus 400 times the Gram of the exterior mean."""
    H, _ = bounds(s.context_sizes)
    M = products(s, o)
    base = [rooted(s, o, d)[0] for d in degrees(s.views[o])]
    slots = (0, 1, 4, 5)
    target = (1, 2, 2, 1)
    K = [
        [o[0]**2 * total(z[i][j] for z in base) for j in range(8)]
        for i in range(8)
    ]
    for i, r in enumerate(slots):
        for j, t in enumerate(slots):
            factor = H * (20 - (H - 20) * int(target[i] == target[j]))
            K[r][t].add(M[i][j], factor)
    return K


def apply(s):
    old = len(s.ids)
    out = {}
    weights = (1, -1, 1, -1, -2, 2, -2, 2)
    for o in sorted(s.views):
        if o[1] <= o[2]:
            K = out[o] = matrix(s, o)
            s.blocks.append(K)
            s.pos.append(total(
                weights[i] * weights[j] * x for i, line in enumerate(K)
                for j, x in enumerate(line)
            ))
    if len(s.ids) != old:
        raise ValueError('Missing prior quotient or incidence data')
    return out
