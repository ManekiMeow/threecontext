"""The sign of the frame on the same pair classes as the edge Gram.
Call after sign_kernel.apply with G,N from edge_commutator.apply.
No theta, spectrum or support is fixed.
"""

from collections import defaultdict
from functools import lru_cache
from math import comb

from model import Form, total


def combine(g, cols):
    # Matrix of new columns specified by sparse linear combinations.
    return [[total(u * v * g[i][j] for i, u in a for j, v in b) for b in cols] for a in cols]


def subtract(g, *others):
    return [
        [x - total(h[i][j] for h in others) for j, x in enumerate(row)] for i, row in enumerate(g)
    ]


def take(g, *positions):
    return [[g[i][j] for j in positions] for i in positions]


def inputs(s, G, N):
    from curvature import tables

    q, w, r, t = tables(s)[:4]
    m, y = defaultdict(Form), defaultdict(Form)
    for p in s.rows(1):
        if p.edges:
            d, h = p.degree(), p.degree(1)
            key = tuple(sorted((d, h)))
            m[d].add(p.g[2][2], 10)
            y[d].add(s.var("d19", "half_product", key), 20)
    out = {}
    for d in sorted(q):
        e = d[::-1]
        k = d[0]
        T = min(d, e)
        # input moments scaled by 100. Columns 1,p_i,q_{i,B}+q_{i,C}.
        a = 100 * r[d]
        b = 10 * t[d]
        c = 100 * (q[d] + q[e])
        bb = 2 * s.var("d19", "half_second", T)
        bc = 10 * (w[d] + w[e])
        cc = 100 * (
            s.var("four", "diag", d) + s.var("four", "diag", e) + 2 * s.var("four", "diag_mix", T)
        )
        diag = combine(
            [[a, b, c], [b, bb, bc], [c, bc, cc]],
            [[(1, 1)], [(0, -1), (1, -3), (2, 2)], [(0, 1), (1, -9)]],
        )
        # Average 100 Delta times 1,p_i,q, where Delta=d_B-9m/10.
        qm = 8 * (s.var("four", "qm", d, 1) + s.var("four", "qm", e, 0))
        u = k * a - 90 * m[d]
        v = k * b - 9 * y[d]
        z = k * c - 90 * qm
        weighted = [u - v, 2 * z - u - 3 * v, u - 9 * v]

        # Observed columns Psi, S, H=S^2 on B edges and nonedges.
        def obs(g, e):
            M = combine(
                g,
                [
                    [(1, 1)],
                    [(0, 2 - e), (1, -3)],
                    [(0, 4 - 3 * e), (1, -9), (2, -4), (3, -4), (4, 4)],
                ],
            )
            return [[10 * x for x in line] for line in M]

        out[d] = (b, diag, obs(G[d], 1), obs(N[d], 0), weighted)
    return out


def measures(s, ds, dim):
    parts = range(2 if dim else 3)

    def coeff(a, j):
        if a == 2:
            return [(k, comb(j, k) * (-3) ** (j - k)) for k in range(j + 1)]
        return [(j, (-1) ** (a * j))]

    def scale(a, j):
        return (3 if a == 2 else 2) ** j

    def eps(a, h):
        return 1 if a == 0 or h % 2 == 0 else -1

    # Row measure of g_i^circ, scaled by 100.
    roots = {}
    for d in ds:
        V = [
            [
                100 * scale(a, j) * s.var("four", "frame", "v", min(d, d[::-1]), a, j)
                for j in range(6)
            ]
            for a in parts
        ]
        roots[d] = [
            [
                total(eps(a, h) * c * V[a][k] for a in parts for k, c in coeff(a, j))
                for j in range(6)
            ]
            for h in range(2)
        ]

    # Compressed trace kernel sum_X tr X f X g, scaled by 12.
    @lru_cache(None)
    def kernel(a, b, i, j):
        if (a, b, i, j) > (b, a, j, i):
            return kernel(b, a, j, i)
        return 27 * scale(a, i) * scale(b, j) * s.var("four", "frame", "k", a, b, i, j)

    def pair(h, i, k, j):
        out = Form()
        for a in parts:
            for b in parts:
                for r, c in coeff(a, i):
                    for t, z in coeff(b, j):
                        out.add(kernel(a, b, r, t), 12 * c * z * eps(a, h) * eps(b, k))
            for z, c in enumerate((9, 6, 1)):
                for r, t in coeff(a, i + j + z):
                    out.add(
                        s.var("four", "frame", "u", a, r), c * t * eps(a, h + k) * 18 * scale(a, r)
                    )
        return out

    keys = [(h, i) for h in range(2) for i in range(3)]
    K = [[pair(*a, *b) for b in keys] for a in keys]
    return roots, K


def apply(s, G, N, *, dim=False):
    data = inputs(s, G, N)
    roots, K = measures(s, data, dim)
    build(s, data, roots, K)


def build(s, data, roots, K, *, target_totals=None, n=30):
    # A sign bit h and exponent j specify J^h S^j, J=sgn S, J^2=I
    # on the state complement. The first column is p_i^.5 psi.
    keys = [(h, i) for h in range(2) for i in range(3)]

    def full(p, R, f=0):
        mat = [[Form() for _ in range(7)] for _ in range(7)]
        mat[0][0] = (2 if not f else 6) * p
        for ell, (h, i) in enumerate(keys, 1):
            for m, (k, j) in enumerate(keys, 1):
                r = R[h ^ k]
                mat[ell][m] = 2 * r[i + j] if not f else 3 * r[i + j] + r[i + j + 1]
        return mat

    def lift(d, g, kind):
        # Extend observed coefficients Psi,S,H to J,L=|S|,V=S|S|.
        a = [row.copy() + [None] * 3 for row in g] + [[None] * 6 for i in range(3)]
        for i in range(6):
            for j in range(max(i, 3), 6):
                a[i][j] = a[j][i] = 100 * s.var("four", "sgn_pair", d, kind, i, j)
        s.blocks.append(a)
        # g_i^circ is implicit on all four classes.
        col = {"diag": [(0, 8), (2, 1)], "edge": [(0, 2), (1, 1)], "rest": [(0, -1)]}[kind]
        return combine(a, [[(0, 1)], col] + [[(i, 1)] for i in range(1, 6)])

    def charge(g, w):
        # Gram of S,H,L,V dominated by sum(delta_j Gram(g,Sg,Jg,Lg)).
        ids = (0, 1, 3, 4)
        top = [
            [w[h ^ k][i + j] for k, j in (keys[b] for b in ids)] for h, i in (keys[b] for b in ids)
        ]
        s.blocks.append(subtract(top, take(g, 2, 3, 5, 6)))

    def diff(U, V):
        return [[a - b for a, b in zip(x, y)] for x, y in zip(U, V)]

    def twice(g):
        return [[2 * x for x in row] for row in g]

    edge, rest, diag = {}, {}, {}
    for d, (p, gg, ge, gn, w) in data.items():
        e = d[::-1]
        edge[d] = lift(d, ge, "edge")
        rest[d] = lift(d, gn, "rest")
        R = roots[d]
        X, Y = edge[d], rest[d]
        # B contains psi. The reduced columns have zero state inner product.
        for j in range(1, 7):
            s.eq.append(X[0][j] + Y[0][j])
        s.blocks.append(subtract(full(p, R), twice(X), twice(Y)))
        w = [w, [100 * s.var("four", "sgn_weight", d, j) for j in range(3)]]
        totalB = R if target_totals is None else target_totals[d][1]
        charge(X, w)
        charge(Y, diff(totalB, w))
        if d <= e:
            diag[d] = lift(d, gg, "diag")
    totalA = [[Form() for _ in keys] for _ in keys]
    for d, (p, *_) in data.items():
        e = d[::-1]
        R = roots[d]
        A2 = subtract(full(p, R, 1), *(twice(X[u]) for X in (edge, rest) for u in (d, e)))
        for i in range(6):
            for j in range(6):
                totalA[i][j].add(A2[i + 1][j + 1])
        if d > e:
            continue
        s.blocks.append(subtract(full(p, R), twice(edge[d]), twice(edge[e])))
        X = diag[d]
        # Diagonal S^2 is delta_i, so H+9 Psi acts as the scalar one.
        for j, (b, k) in enumerate(keys, 1):
            s.eq.append(X[3][j] + 9 * X[0][j] - R[b][k])
        Y2 = subtract(A2, twice(X))
        for j in range(7):
            s.eq.append(Y2[1][j] + Y2[0][j])
        s.blocks.append(take(Y2, 0, 2, 3, 4, 5, 6))
        w = [[X[3][j] for j in ids] for ids in ((1, 2, 3), (4, 5, 6))]
        totalD = R if target_totals is None else target_totals[d][0]
        charge(X, w)
        charge(Y2, twice(diff(totalD, w)))
    # Uniformly average over 2n choices of root and context naming.
    # K is 12 times the sum of traces, totalA is twice the Gram scaled by 100.
    for i in range(6):
        for j in range(6):
            if i >= 3 and i <= j or i < 3 and j >= 3:
                s.eq.append((3 * n) * totalA[i][j] - 50 * K[i][j])
