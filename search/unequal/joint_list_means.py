"""Small fixed Gram blocks for directional list means and transfer classes.

Only the incidence and full quotient coordinates are used.
"""
from joint_spectral import bounds, degrees, root, reversed_root, pair
from joint_list_variance import correction, cross_terms
from joint_quotient import cross
from unequal import Form


def own(s, o):
    """100 times the projected event Grams, centered on the state."""
    a = o[0]
    for d in degrees(s.views[o]):
        t = 10 * root(s, o, d, "t")
        v = 10 * root(s, o, d, "w")
        w = 10 * root(s, *reversed_root(o, d), "w")
        z = root(s, o, d, "second")
        M = ((t, v, w), (v, v, Form()), (w, Form(), w))
        yield d, d, [[a * (r - z) for r in row] for row in M]
    for p in s.views[o].rows(0):
        L = ([1], p.proj(0, 1), p.proj(0, 2))
        R = ([2], p.proj(1, 1), p.proj(1, 2))
        z = pair(s, o, p, "product")
        yield p.degree(), p.degree(1), [
            [a * (a - 1) * (10 * p.inner(x, y) - z) for y in R] for x in L
        ]


def local(s, o):
    """Use every source class except one, and just two exterior means."""
    keep = degrees(s.views[o])[:-1]
    M = [[Form() for _ in range(2 + 3 * len(keep))] for _ in range(2 + 3 * len(keep))]
    delta = correction(s, o)
    for i in range(2):
        for j in range(2):
            M[i][j] = delta[i][j]
    terms = cross_terms(s, o)
    for l, d in enumerate(keep):
        for j in range(2):
            for k in range(2):
                r = 3 + 3 * l + k
                M[j][r] = M[r][j] = terms[j, d, k]
    for d, e, block in own(s, o):
        if d in keep and e in keep:
            r = 2 + 3 * keep.index(d)
            t = 2 + 3 * keep.index(e)
            for i, row in enumerate(block):
                for j, val in enumerate(row):
                    M[r + i][t + j].add(val)
    for i in range(len(M)):
        for j in range(i):
            M[i][j] = M[j][i]
    return M


def weighted(s, shift=3):
    """Compress both complete quotient tests to the six directed means."""
    shape = s.context_sizes
    H = bounds(shape)[0]
    groups = {o: degrees(v) for o, v in s.views.items()}
    keys = [(x, y, z) for x in range(3) for y in range(3) if y != x for z in range(3)]
    pos = {k: i for i, k in enumerate(keys)}
    M = [[Form() for _ in keys] for _ in keys]

    def include(p, d, e, block, same):
        x, y, z = p
        right = (y, z) if same else (x, z)
        for k, u in enumerate((y, z)):
            for l, v in enumerate(right):
                weight = (d[k] - shift) * (e[l] - shift)
                if weight:
                    for i, row in enumerate(block):
                        r = pos[x, u, p[i]]
                        for j, val in enumerate(row):
                            if val is not None:
                                t = pos[x if same else y, v, p[j]]
                                M[r][t].add(val, weight)

    for x, a in enumerate(shape):
        p = x, *sorted({0, 1, 2} - {x})
        o = tuple(shape[i] for i in p)
        for d, e, block in own(s, o):
            include(p, d, e, block, True)
        for y in range(x+1, 3):
            p = x, y, 3 - x - y
            o = tuple(shape[i] for i in p)
            for q in s.views[o].rows(1):
                z = pair(s, o, q, "product")
                f = a * shape[y]
                u = f * (10 * q.g[1][2] - z)
                v = f * (10 * q.inner([2], q.proj(0, 2)) - z)
                include(p, q.degree(), q.degree(1),
                        ((u, u, v), (None, u, None), (None, v, v)), False)
            for (d,e), (uv, av, ub) in cross(s, "full", o, groups).items():
                include(p, d, e,
                        ((None,None,None), (uv,None,ub), (av,None,None)), False)
    for i in range(len(M)):
        for j in range(i):
            M[i][j] = M[j][i]
    F = [
        [(H * int(keys[i][2] == keys[j][2]) - 20) * x for j, x in enumerate(row)]
        for i, row in enumerate(M)
    ]
    return M, F


def apply(s, *, classes=True, directions=True):
    old = len(s.ids)
    out = {}
    if classes:
        for o in sorted(s.views):
            if o[1] <= o[2]:
                out[o] = local(s, o)
    if directions:
        out["all"], out["frame"] = weighted(s)
    if old != len(s.ids):
        raise ValueError("Missing prior quotient coordinates")
    s.blocks.extend(out.values())
    return out
