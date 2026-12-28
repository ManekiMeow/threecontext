"""Frame and probability moments in the unequal two-root relaxation."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import prod

from unequal import Form, total
from profiles import cap as sector_cap, sym


def key(v, p):
    """Undirected pair, including the orientation of its two residual contexts."""
    return min(k for k, _, _ in sym(v.context_sizes, p.colours[1], bool(p.edges), p.counts))


def square(v, p):
    assert p.edges
    return v.bank.var("joint", "square", key(v, p))


def product(v, p):
    assert p.edges
    return 2 * v.bank.var("joint", "half_product", key(v, p))


def second(v, d):
    a, b, c = v.context_sizes
    k = min(((a, b, c), d), ((a, c, b), d[::-1]))
    return 2 * v.bank.var("joint", "half_second", k)


def cap(v, d):
    f = sector_cap(v.context_sizes[1:], d)
    if 2 in d:
        f = min(f, Fraction(22090, 23425))
    if 3 in d:
        f = min(f, Fraction(710, 640))
    return f.as_integer_ratio()


def apply(s):
    q, y, w, mass, defect = (defaultdict(Form) for _ in range(5))
    seen = set()
    for o, v in s.views.items():
        a, b, c = o
        for p in v.rows(1):
            if not p.edges:
                continue
            d, h = p.degree(), p.degree(1)
            z, u = square(v, p), product(v, p)
            r, t, other, x = p.r, p.g[1][1], p.g[2][2], p.g[1][2]
            e = v.energy[p.counts]
            m, n = cap(v, d)
            s.pos.extend([m * z - n * e, m * other - n * u])
            name = key(v, p)
            if name not in seen:
                seen.add(name)
                l, f = cap(s.views[b, a, c], h)
                s.pos.append(n * f * u - m * f * other - n * l * t + m * l * r)
                s.blocks.append([[z, x], [x, u]])
            q[o, d].add(z, b)
            y[o, d].add(u, b)
            w[o, d].add(e, b)
            mass[o, d].add(other, b)
            defect[o, d].add(100 * r - 90 * (t + other) + 81 * u, b)

    zero = Form()
    deficits = {}
    for o, v in s.views.items():
        a, b, c = o
        opp = (a, c, b)
        degrees = sorted({p.degree() for p in v.rows(0)})
        deficits[o] = total(defect[o, d] for d in degrees)
        for d in degrees:
            i, j = (o, d), (opp, d[::-1])
            group = list(v.rows(0, d))
            r = total(p.r for p in group)
            t = total(p.g[1][1] for p in group)
            s.pos.append((b - 9) * (100 * r - 90 * t) - defect[i])
            if i > j:
                continue
            m, n = cap(v, d)
            h = second(v, d)
            zr, vr = r - q[i] - q[j], t - w[i] - w[j]
            mr, ur = 10 * r - mass[i] - mass[j], 10 * t - y[i] - y[j]
            s.pos.extend([m * zr - n * vr, m * t - n * h])
            s.blocks.append([[zr, t], [t, ur]])
            sectors = [(d[0], q[i], w[i], mass[i], y[i])]
            if i != j:
                sectors.append((d[1], q[j], w[j], mass[j], y[j]))
            sectors.append((min(9, b + c - 9 - sum(d)), zr, vr, mr, ur))
            for k, z, e, l, u in sectors:
                g, f = 10 * k * e - 9 * h, 10 * k * t - 9 * u
                s.pos.append(m * (10 * k * z - 9 * t) - n * g)
                s.blocks.append(
                    [
                        [g, f, zero, zero],
                        [f, 10 * k * l, 9 * u, 9 * l],
                        [zero, 9 * u, 9 * h, 9 * t],
                        [zero, 9 * l, 9 * t, 9 * r],
                    ]
                )
            s.blocks.append(
                [
                    [h, w[i], w[j], vr],
                    [w[i], q[i], zero, zero],
                    [w[j], zero, q[j], zero],
                    [vr, zero, zero, zr],
                ]
            )
    sizes = s.context_sizes
    bound = 200 * prod(k - 9 for k in sizes) * s.one
    for i, j in combinations(range(3), 2):
        a, b, c = sizes[i], sizes[j], sizes[3 - i - j]
        bound.add(deficits[a, b, c], -a * (c - 9))
    s.pos.append(bound)
