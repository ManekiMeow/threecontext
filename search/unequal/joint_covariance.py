"""Use the variance of root and neighbor masses across marked pairs."""

from collections import defaultdict
from unequal import total, Form
from joint_spectral import pair, root, reversed_root
from joint_density import cap
from twice import arrow


def moment(s, o, p, flip=False):
    a, b, c = o
    dest = p.colours[1]
    d, h = p.degree(), p.degree(1)
    if p.edges:
        if flip:
            return s.var("wedge_second", (b, a, c), h, d)
        return s.var("wedge_second", o, d, h)
    n = p.counts
    if flip:
        n = p.renamed(True, False).counts
        if dest:
            o = (b, a, c)
    key = (o, n)
    if not dest:
        key = min(key, ((a, c, b), (n[0], n[2], n[1])))
    return s.var("pair_t2", dest, *key)


def rooted(s, o, d, dest, mode):
    a, b, c = o
    v = s.views[o]
    n = b if dest else a - 1
    rev, e = reversed_root(o, d)

    def r(name):
        return root(s, o, d, name)

    def z(name):
        return root(s, rev, e, name)

    u, t, h, m, y, mm, mn = (r(k) for k in ("r", "t", "second", "m", "y", "mass2", "mass_mix"))
    l, x, ll = (z(k) for k in ("m", "y", "mass2"))
    group = list(v.rows(dest, d))
    jj = n * total(moment(s, o, p, True) for p in group)
    s.eq.append(total(moment(s, o, p) for p in group) - h)
    top = [
        [n * h, n * y, n * x, 10 * t if dest else 10 * t - h],
        [n * y, n * mm, n * mn, 10 * m if dest else 10 * m - y],
        [n * x, n * mn, n * ll, 10 * l if dest else 10 * l - x],
    ]
    top.append([row[3] for row in top] + [jj])
    # Gram of t_i, M_B, M_C, t_j, and partner class indicators.
    columns = defaultdict(lambda: [Form() for _ in range(5)])
    for p in group:
        degree = p.degree(1)
        if mode == "side":
            degree = tuple(max(2, min(k, 4)) for k in degree)
        common = tuple(min(2, z[2]) for z in p.counts[1:])
        key = (bool(p.edges), degree, common)
        for row, val in zip(
            columns[key],
            (
                p.g[1][1],
                p.inner([0], p.neighbours(1)),
                p.inner([0], p.neighbours(2)),
                p.g[2][2],
                p.r,
            ),
        ):
            row.add(val, n)
    arrow(s, top, columns.values())


def apply(s, mode="full"):
    from joint_density import key

    for o, v in s.views.items():
        a, b, c = o
        for dest in (0, 1):
            for p in v.rows(dest):
                d = p.degree()
                num, den = cap(v, d)
                h = moment(s, o, p)
                t = p.g[1][1]
                s.pos.append(num * t - den * h)
                if p.edges:
                    continue
                y = pair(s, o, p, "product")
                w = p.g[2][2]
                if (o, dest, False, p.counts) == key(v, p):
                    g = moment(s, o, p, True)
                    s.blocks.append([[p.r, t, w], [t, h, y], [w, y, g]])
                if not dest:
                    if not any(z[2] for z in p.counts):
                        s.pos.append(10 * t - 9 * h - y)
                    if any(not min(z[:2]) for z in p.counts[1:]):
                        s.pos.append(16 * t - 9 * h - 9 * y)
                for side in range(1 + dest, 3):
                    # t_i^2 <= M_side * t_i q_side.
                    proj = p.proj(0, side)
                    s.pos.append(10 * d[side - 1] * p.inner(proj, proj) - 9 * h)
        for d in sorted({p.degree() for p in v.rows(0)}):
            if (o, d) <= reversed_root(o, d):
                rooted(s, o, d, 0, mode)
            rooted(s, o, d, 1, mode)
