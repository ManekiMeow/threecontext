"""Small squared-defect cuts with no extra variables.

After edge_commutator.apply(s), call apply(s,G,N,edge_tables).
edge_tables[(d,h)] is the original 5-column Gram g for d<=h.
If using signed_paths.apply, keep these cuts as well.
"""

from collections import defaultdict

from model import Form, total


def dot(g, a, b):
    return total(x * y * g[i][j] for i, x in enumerate(a) for j, y in enumerate(b) if x * y)


def add(s, L, M, R):
    s.blocks.append([[L, M], [M, R]])


def profile(s, g, r, ell, v, y):
    # Table G scaled by 100 for a uniform ordered pair, as are all RHS.
    # ell,v are [t_i],[t_j] and y is [t_i t_j] on this profile.
    b = (1, -9, -4, -4, 4)
    u = dot(g, (0, 1, 0, 0, 0), b)
    s.pos.append(100 * r - 90 * (ell + v) + 81 * y - dot(g, b, b))
    add(s, 10 * ell - 9 * y, u, 10 * v - 9 * y)


def edges(s, edge_tables):
    for p in s.rows(1):
        if not p.edges:
            continue
        d, h = p.degree(), p.degree(1)
        if d <= h:
            y = 2 * s.var("d19", "half_product", (d, h))
            profile(s, edge_tables[d, h], p.r, p.g[1][1], p.g[2][2], y)


def grouped(s, g, u, v, b, c, edge):
    # For columns g-u-v, u, v projected off the state, take their
    # inner products with Sg_j. The input u denotes the scalar weight.
    cols = (
        (0 if edge else -1, 3, 2, 2, -2),
        (int(edge), -3, -2, 0, 2),
        (0 if edge else 3, -3, 0, -2, 0),
    )
    diag = (u - b - c, b, c)
    a = (-1, 1, 1)
    s.blocks.append(
        [
            [
                (diag[i] if i == j else Form()) - a[i] * a[j] * v - 10 * dot(g, x, y)
                for j, y in enumerate(cols)
            ]
            for i, x in enumerate(cols)
        ]
    )


def aggregate(s, G, N):
    from curvature import tables

    q, _, r, t = tables(s)[:4]
    m, y = defaultdict(Form), defaultdict(Form)
    for p in s.rows(1):
        if p.edges:
            d, h = p.degree(), p.degree(1)
            key = tuple(sorted((d, h)))
            m[d].add(p.g[2][2], 10)
            y[d].add(s.var("d19", "half_product", key), 20)
    for d in sorted(q):
        e = d[::-1]
        k = d[0]
        # u,v,b,c are 100 times the averages of Delta times 1,p_i,q_B,q_C.
        u = 100 * k * r[d] - 90 * m[d]
        v = 10 * k * t[d] - 9 * y[d]
        b = 100 * k * q[d] - 720 * s.var("four", "qm", d, 1)
        c = 100 * k * q[e] - 720 * s.var("four", "qm", e, 0)
        grouped(s, G[d], u, v, b, c, True)
        grouped(s, N[d], 100 * r[d] - u, 10 * t[d] - v, 100 * q[d] - b, 100 * q[e] - c, False)


def apply(s, G, N, edge_tables):
    edges(s, edge_tables)
    aggregate(s, G, N)


def link_sign(s, edges):
    """Charge the S|S| column to both endpoint deficits on each edge class."""
    from signed_paths import combine

    acc = defaultdict(lambda: [Form() for _ in range(3)])
    for p in s.rows(1):
        if not p.edges:
            continue
        d, h = p.degree(), p.degree(1)
        if d > h:
            continue
        key = d, h
        g = edges[key]  # Y, state, U, V, z all in units of 100 per uniform ordered pair
        z = combine(g, [[(0, 1), (1, -3)], [(0, 1), (1, -9), (2, -4), (3, -4), (4, 4)]])
        a, b, c = [10 * s.var("four", "radial", key, l) for l in range(3)]
        cap = 100 * p.r - 90 * (p.g[1][1] + p.g[2][2]) + 81 * g[1][1]
        s.pos.append(cap - c)
        s.blocks.append([z[0] + [a], z[1] + [b], [a, b, c]])
        for t in set(key):
            for x, y in zip(acc[t], (a, b, c)):
                x.add(y)
    for d, vals in sorted(acc.items()):
        for i, v in zip((1, 2, 5), vals):
            s.eq.append(10 * s.var("four", "sgn_pair", d, "edge", i, 5) - v)
