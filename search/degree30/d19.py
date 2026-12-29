"""Frame-energy cuts for exchangeable two-root GHZ moments.

Apply after Projected.build(). The only auxiliary variables have prefix
'd19' and absolute value at most one. Coefficients are integers.
"""

from collections import defaultdict
from model import Form, total


def cap(degree, enhanced=False):
    """Upper bound on 10 p, as numerator and denominator."""
    a, b = sorted(degree)
    if a == 1:
        return 2, 5
    if enhanced:
        if b == 6:
            return 25, 27
        if b == 5:
            return (200, 189) if a == 3 else (40, 39)
    if a == 2:
        # Sector inequality, except (2,7) which uses note 71.
        return {2: (25, 27), 3: (40, 39), 7: (5, 9)}.get(b, (28, 27))
    return 10, 9


def apply(s, *, dimension19=True, enhanced=False):
    """Require the unweighted overlaps to extend existing pair energies."""
    # E[1_{d_i=d} sum_{j in B} |<g_i,g_j>|^2], and analogues for
    # (10 p_i) (10 p_j), (10 p_i) |<g_i,g_j>|^2 and deficit products.
    q, y, w, defect = (defaultdict(Form) for _ in range(4))
    for p in s.rows(1):
        if not p.edges:
            continue
        d, h = p.degree(), p.degree(1)
        name = tuple(sorted((d, h)))
        z = s.var("d19", "square", name)
        u = 2 * s.var("d19", "half_product", name)
        r, t, v, x = p.r, p.g[1][1], p.g[2][2], p.g[1][2]
        e = s.energy[p.counts]
        a, b = cap(d, enhanced)
        # 10 p_i <= a/b. Edge energy uses the first endpoint as root.
        s.pos.extend([a * z - b * e, a * v - b * u])
        if enhanced and d[0] == 2 and d[1] in (2, 3, 4, 5):
            # t_i <= a/b - (k/l) (10/9 - t_j) on this edge.
            k, l = {2: (7, 48), 3: (27, 169), 4: (11, 75), 5: (20, 169)}[d[1]]
            rev = s.energy[p.renamed(True, False).counts]
            s.pos.append(9 * l * (a * z - b * e) - b * k * (10 * z - 9 * rev))
        if d <= h:
            c, f = cap(h, enhanced)
            s.pos.append(b * f * u - a * f * v - b * c * t + a * c * r)
            s.blocks.append([[z, x], [x, u]])
        q[d].add(z, 10)
        y[d].add(u, 10)
        w[d].add(e, 10)
        defect[d].add(100 * r - 90 * (t + v) + 81 * u, 10)  # 100 times the product
    rows = defaultdict(list)
    for p in s.rows(0):
        rows[p.degree()].append(p)
    for d, group in sorted(rows.items()):
        r = total(p.r for p in group)
        t = total(p.g[1][1] for p in group)
        s.pos.append(100 * r - 90 * t - defect[d])
        if d > d[::-1]:
            continue
        a, b = cap(d, enhanced)
        z = q[d] + q[d[::-1]]
        u = y[d] + y[d[::-1]]
        v = w[d] + w[d[::-1]]
        s.pos.append(a * (r - z) - b * (t - v))
        s.blocks.append([[r - z, t], [t, 10 * t - u]])
    # An independently deficit-weighted triple sees at most two edges.
    s.pos.append(20 * s.one - 3 * total(defect.values()))
    if dimension19:
        # 60 times sum(q) is tr F^2 - 30, counting both directions.
        Q = total(q.values())
        s.pos.extend([27 * s.one - 80 * Q, 6720 * Q - 2229 * s.one])
