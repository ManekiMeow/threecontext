"""Gram tests for commutator columns on edges and nonedges.

Call after coupled.apply(..., local=True) and curvature.apply().  All new
variables have absolute value <= 1.  No optimizer or numerical constants.
"""

from collections import defaultdict

from curvature import tables
from model import Form, total


def inputs(s):
    """Scale all moments by ten, except w=[t_i q_i]."""
    q, w, r, t, K, U, k, _ = tables(s)
    data = {}
    for d in sorted(q):
        data[d] = (
            10 * r[d],
            t[d],
            10 * q[d],
            10 * K[d],
            10 * U[d],
            10 * s.var("four", "C", d),
            10 * s.var("four", "X", min(d, d[::-1])),
            10 * k[d] - 9 * w[d] + 9 * t[d],
        )
    pairs = {}
    for p in s.rows(1):
        if not p.edges:
            continue
        d, h = p.degree(), p.degree(1)
        if d > h:
            continue
        key = d, h
        pairs[key] = (
            100 * s.var("d19", "square", key),
            10 * p.g[1][2],
            2 * s.var("d19", "half_product", key),
        )
    return data, pairs


def apply(s, *, nonedges=True, edge_tables=None):
    return build(s, *inputs(s), nonedges=nonedges, edge_tables=edge_tables)


def build(s, data, pairs, *, nonedges=True, edge_tables=None):
    # Edge columns Y, r, U, V, z swap under reversal to Y, r, U, -z, -V.
    def flip(i):
        return [0, 1, 2, 4, 3][i]

    def sign(i):
        return -1 if i >= 3 else 1

    G = defaultdict(lambda: [[Form() for _ in range(5)] for _ in range(5)])
    for (d, h), (Y, j, l) in sorted(pairs.items()):
        g = [[None] * 5 for _ in range(5)]
        g[0][0], g[0][1], g[1][0], g[1][1] = Y, j, j, l
        for i in range(5):
            for a in range(max(2, i), 5):
                if g[i][a] is not None:
                    continue
                v = 10 * s.var("four", "edge_comm", d, h, i, a)
                g[i][a] = g[a][i] = v
                if d == h:
                    g[flip(i)][flip(a)] = g[flip(a)][flip(i)] = (sign(i) * sign(a)) * v
        s.blocks.append(g)
        if edge_tables is not None:
            edge_tables[d, h] = g
        for i in range(5):
            for a in range(5):
                G[d][i][a].add(g[i][a])
                if d != h:
                    G[h][flip(i)][flip(a)].add(g[i][a], sign(i) * sign(a))

    # a=<Pi_A u,z>, b=<Pi_A u,w>.
    a, b = {}, {}
    for d, (_, _, q, K, U, V, X, k) in data.items():
        a[d] = 10 * s.var("four", "comm_uz", d)
        b[d] = 10 * s.var("four", "comm_uw", d)
        s.eq.append(4 * (a[d] + b[d]) - k)
        s.eq.extend([G[d][0][2] - q + K, G[d][0][3] + U, G[d][0][4] - V])
    s.eq.append(total(a[d] - data[d][6] for d in data))
    s.eq.append(total(b[d] - data[d][6] for d in data))

    N = {}
    for d, (r, p, q, K, U, V, X, _) in data.items():
        e = d[::-1]
        _, _, q1, K1, _, V1, _, _ = data[e]
        h, j = G[d], G[e]
        if d <= e:
            # g_i-u-v, sqrt(p_i) psi, U, V, z, w after removing all neighbours.
            left, right = K + U - q, K1 + U - q1
            g = [
                [r - q - q1, -1 * p, left, right, -1 * V, -1 * V1],
                [-1 * p, p, Form(), Form(), p, p],
                [left, Form(), q - K, -1 * U, V - a[d], -1 * b[d]],
                [right, Form(), -1 * U, q1 - K1, -1 * b[e], V1 - a[e]],
                [-1 * V, p, V - a[d], -1 * b[e], V, X],
                [-1 * V1, p, -1 * b[d], V1 - a[e], X, V1],
            ]
            for f, perm in ((h, (0, 1, 2, 3, 4)), (j, (0, 1, 3, 2, 5))):
                for i in range(1, 5):
                    for k in range(1, 5):
                        g[perm[i]][perm[k]] = g[perm[i]][perm[k]] - f[i][k]
            s.blocks.append(g)

        if not nonedges:
            continue
        # Coefficients of w, sqrt(p_i) psi, U, V, z on B non-neighbours.
        n = [[None] * 5 for _ in range(5)]
        n[0] = [V1, p, -1 * b[d], V1 - a[e], X]
        n[1] = [p, p - h[1][1], -1 * h[1][2], -1 * h[1][3], p - h[1][4]]
        for i in range(2, 5):
            for k in range(2):
                n[i][k] = n[k][i]
            for k in range(i, 5):
                n[i][k] = n[k][i] = 10 * s.var("four", "nonedge_comm", d, i, k)
        s.blocks.append(n)
        N[d] = n

        # g_i, v, U, V, z after removing the full B space.
        g = [
            [r - q, q1, K - q, U, -1 * V],
            [q1, q1 - V1, b[d] - U, q1 - K1 - V1 + a[e], -1 * X],
            [K - q, b[d] - U, q - K, -1 * U, V - a[d]],
            [U, q1 - K1 - V1 + a[e], -1 * U, q1 - K1, -1 * b[e]],
            [-1 * V, -1 * X, V - a[d], -1 * b[e], V],
        ]
        for i in range(2, 5):
            for k in range(2, 5):
                g[i][k] = g[i][k] - n[i][k] - h[i][k]
        s.blocks.append(g)

    if nonedges:
        # Nonedge reversal maps V,z to w-z,w-V respectively.
        for i in range(3):
            s.eq.append(total(n[i][3] + n[i][4] - n[i][0] for n in N.values()))
        s.eq.append(
            total(n[3][3] - n[4][4] + 2 * n[0][4] - n[0][0] for n in N.values())
        )
    return G, N
