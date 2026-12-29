"""Rescaled local Grams of the orthogonal deficit components."""

from itertools import product

from joint_spectral import pair
from unequal import Form, total


def profiles(s):
    """Directed profiles up to interchanging unused target contexts."""
    for o, v in s.views.items():
        _a, b, c = o
        for p in v.pairs.values():
            if not p.colours[1] and (b, p.counts[1]) > (c, p.counts[2]):
                continue
            yield o, p


def cells(p, side):
    own = p.colours[side]
    dest = p.colours[1 - side]

    def neighborhood(a):
        row = Form((j, 1) for j, (b, t) in enumerate(p.cells, 3) if b == a and t & (1 << side))
        if p.edges and a == dest:
            row[2 - side] = 1
        return row

    state = Form({0: 1})
    body = Form({1 + side: -3})
    n, z = [], []
    for a in range(3):
        if a == own:
            continue
        row = neighborhood(a)
        if a == dest:
            state.add(row, -2)
            continue
        vector = Form((i, 3) for i in p.proj(side, a))
        n.append(row)
        z.append(vector)
        state.add(row, -1)
        body.add(vector)
    return n + [state], z + [body]


def inner(p, u, v):
    result = Form()
    for i, x in u.items():
        for j, y in v.items():
            if x * y:
                result.add(p.g[i][j], x * y)
    return result


def signed(n, z):
    for sign in product((-1, 1), repeat=len(n) - 1):
        a, b = (total(t * r for t, r in zip((*sign, 1), rows)) for rows in (n, z))
        yield a - b, b


def weights(s, o, p):
    x = 90 * p.g[1][1]
    y = 90 * p.g[2][2]
    w = 81 * pair(s, o, p, "product")
    return ((100 * p.r - x - y + w, y - w), (x - w, w))


def arrows(s, o, p, complement=False):
    left = list(signed(*cells(p, 0)))
    right = list(signed(*cells(p, 1)))
    d = weights(s, o, p)
    for k in range(1 + int(complement)):
        for i, u in enumerate(left):
            for j, (v, w) in enumerate(right):
                x, y = inner(p, u[k], v), inner(p, u[k], w)
                yield (k, i, j), [[p.r, x, y], [x, d[k][0], Form()], [y, Form(), d[k][1]]]


def entry(s, o, p, side, label):
    """Each label belongs to the directed pair. Only unused contexts may swap."""
    a, b, c = o
    dest = p.colours[1]
    n = p.counts
    index = o, dest, bool(p.edges), n, side
    if not dest:
        index = min(index, ((a, c, b), dest, False, (n[0], n[2], n[1]), 3 - side))
    return (100 if label.startswith("target") else 1) * s.var("tt_rescale", *index, label)


def split(s, o, p, label, total_mass):
    result = [entry(s, o, p, side, label) for side in range(1 + p.colours[1], 3)]
    return result + [total_mass - total(result)]


def rescaled(s, o, p, complement=False):
    """Use one normalized source component list against all weighted target cells."""
    first, z0 = cells(p, 0)
    target, z1 = cells(p, 1)
    left = [x - y for x, y in zip(first, z0)] if not complement else z0
    right = [x - y for x, y in zip(target, z1)]
    k = len(left)
    assert len(right) == k
    source = split(s, o, p, "source_z" if complement else "source_r", p.r)
    d = weights(s, o, p)
    n = split(s, o, p, "target_n", d[0][0] + d[0][1])
    z = split(s, o, p, "target_z", d[0][1])
    if complement:
        n = [10 * inner(p, t, t) - v for t, v in zip(target, n)]
        z = [10 * inner(p, t, t) - v for t, v in zip(z1, z)]
    f = 30 * p.g[2][2] - 27 * pair(s, o, p, "product")
    if complement:
        f = 30 * p.g[2][2] - f
    G = [[Form() for _ in range(3 * k)] for _ in range(3 * k)]
    for i, r in enumerate(left):
        G[i][i] = source[i]
        for j, t in enumerate(right + z1, k):
            G[i][j] = G[j][i] = inner(p, r, t)
    for i in range(k):
        a, b = i + k, i + 2 * k
        u = f if i < k - 1 else (4 - k) * f
        G[a][a] = n[i] - 2 * u + z[i]
        G[a][b] = G[b][a] = u - z[i]
        G[b][b] = z[i]
    return G


def matches(s, complement):
    """Change marked partner and root. Keep the source degree fixed."""
    from joint_spectral import root

    for o, v in s.views.items():
        a, b, c = o
        inv = (a, c, b)
        w = s.views[inv]
        for d in sorted({p.degree() for p in v.rows(0)}):
            rev = d[::-1]
            own = list(v.rows(0, d))
            cross = list(v.rows(1, d))
            other = list(w.rows(1, rev))
            for label in ("source_r", "source_z") if complement else ("source_r",):
                x = total(entry(s, o, p, 2, label) for p in own)
                y = total(entry(s, o, p, 2, label) for p in cross)
                z = b * total(entry(s, o, p, 2, label) for p in cross if p.edges)
                s.eq.extend((x - y, z - d[0] * x))
                if label == "source_z":
                    s.eq.append(x - root(s, inv, rev, "q"))
                # Weight by the common-neighbour count in B. For each
                # y~i in B there are d_A(y)-1 possible same-side partners.
                left = (a - 1) * total(p.counts[1][2] * entry(s, o, p, 2, label) for p in own)
                right = b * total(
                    (p.degree(1)[0] - 1) * entry(s, o, p, 2, label) for p in cross if p.edges
                )
                s.eq.append(left - right)

            # Sum the weight 100 delta_i p_y by changing an intermediate
            # marked partner to the endpoint y in C.
            def mass(p, inv=inv):
                return 10 * p.g[2][2] - 9 * pair(s, inv, p, "product")

            left = (a - 1) * total(entry(s, o, p, 2, "target_n") for p in own)
            right = c * total((p.degree(1)[0] - int(bool(p.edges))) * mass(p) for p in other)
            s.eq.append(left - right)
            left = b * total(entry(s, o, p, 2, "target_n") for p in cross)
            right = c * total(p.degree(1)[1] * mass(p) for p in other)
            s.eq.append(left - right)
            left = b * total(entry(s, o, p, 2, "target_n") for p in cross if p.edges)
            right = c * total(p.counts[2][2] * mass(p) for p in other)
            s.eq.append(left - right)

            # Hold the second endpoint in A fixed instead. For first
            # endpoints in A the missing diagonal omits its own deficit.
            other_view = s.views[b, a, c]
            marks = [p for p in v.rows(0) if p.degree(1) == d]
            partners = [p for p in other_view.rows(1) if p.degree(1) == d]
            m = root(s, inv, rev, "m")
            left = (a - 1) * total(entry(s, o, p, 2, "target_n") for p in marks)
            s.eq.append(left - 10 * (a - 10) * m - 9 * root(s, inv, rev, "y"))
            q = root(s, inv, rev, "w")
            for label, value in (("target_n", 10 * m), ("target_z", 90 * q)):
                left = b * total(entry(s, (b, a, c), p, 2, label) for p in partners)
                s.eq.append(left - (b - 9) * value)
            left = b * total(entry(s, (b, a, c), p, 2, "target_n") for p in partners if p.edges)
            s.eq.append(left - 10 * d[0] * m + 9 * root(s, o, d, "mass_mix"))


def apply(s, *, mode="rescaled", complement=False, match=True):
    """Optional cuts after joint.extend(), with no rank or minimality hypotheses."""
    if mode not in ("rescaled", "arrows"):
        raise ValueError(mode)
    for o, p in profiles(s):
        if mode == "arrows":
            s.blocks.extend(G for _, G in arrows(s, o, p, complement))
        else:
            s.blocks.append(rescaled(s, o, p))
            if complement:
                s.blocks.append(rescaled(s, o, p, True))
    if mode == "rescaled" and match:
        before = len(s.ids)
        matches(s, complement)
        if before != len(s.ids):
            raise ValueError("Install spectral moments first")
