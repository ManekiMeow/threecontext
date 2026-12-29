"""Off-diagonal entries of 4 E^2 on a context couple the third and fifth powers."""

from collections import defaultdict

from coupled import pair_names
from model import Form, total


def apply(s, ordered=True):
    # q, w, r, t, H, K = [q], [tq], [1], [t], [t²], [<x,k>]
    q, w, r, t, H, K, U = (defaultdict(Form) for _ in range(7))
    Y = Form()
    seen = set()
    z = Form()
    for p in s.rows(1):
        if not p.edges:
            continue
        d, h = p.degree(), p.degree(1)
        key = tuple(sorted((d, h)))
        q[d].add(s.var("d19", "square", key), 10)
        w[d].add(s.energy[p.counts], 10)
    for p in s.rows(0):
        d, e = p.degree(), p.degree(1)
        r[d].add(p.r)
        t[d].add(p.g[1][1])
        label, flip = pair_names(p, 0)
        key = 0, label
        prod = 2 * s.var("four", "product", key)
        n = p.counts[1][2]
        m = p.counts[2][2]
        nd = label[0]
        selfdual = n == m and tuple(sorted((d[::-1], e[::-1]))) == nd
        i, j = int(flip), int(not flip and not selfdual)
        a = s.var("four", "path_mix", key, i) if n else z
        b = s.var("four", "path_mix", key, j) if m else z
        uu = s.var("four", "path_norm", key)
        K[d].add(a, 9)
        U[d].add(uu, 9)
        if key in seen:
            continue
        seen.add(key)
        h = p.inner(p.proj(0, 1), p.proj(1, 2))
        k = p.inner(p.proj(0, 2), p.proj(1, 1))
        l, v = p.g[1][1], p.g[2][2]
        A = 40 * (h + k) - 9 * prod
        s.pos.append(100 * p.r - 90 * (l + v) + 81 * prod - 100 * uu)
        s.blocks.append([[10 * l - 9 * prod, A], [A, 10 * v - 9 * prod]])
        if ordered:
            s.pos.extend([16 * p.r - 9 * (l + v) + 54 * path for path in (h, k)])
        u = s.var("four", "norm", key, i) if n else z
        v = s.var("four", "norm", key, j) if m else z
        g = s.var("four", "mix", key) if n and m else z
        x = p.inner([2], p.proj(0, 1))
        y = p.inner([2], p.proj(0, 2))
        block = [
            [10 * prod, 10 * x, 10 * y, A],
            [10 * x, 10 * u, 10 * g, 10 * a],
            [10 * y, 10 * g, 10 * v, 10 * b],
            [A, 10 * a, 10 * b, 10 * uu],
        ]
        R = [j for j, k0 in enumerate([1, n, m, 1]) if k0]
        s.blocks.append([[block[i][j] for j in R] for i in R])
    for d in sorted(q):
        H[d] = 2 * s.var("d19", "half_second", min(d, d[::-1]))
        Y.add(100 * r[d] - 180 * t[d] + 81 * H[d] + 100 * U[d])
    # sum Re tr (4E²)_{AA} (Pi_B)_{AA} = Q + 16 X - 54
    D, C, Q = [32 * s.var("four", "sum", c) for c in "DCQ"]
    X = 32 * s.var("four", "fifth")
    s.eq.append(60 * total(K.values()) - 54 * total(w.values()) - 16 * X + 54 * s.one)
    N = 160 * X - 16 * (D + 2 * C) + 8 * Q - 207 * s.one
    s.pos.append(10 * N - 3 * Y)


def tables(s):
    q, w, r, t, K, U, k, B = (defaultdict(Form) for _ in range(8))
    for p in s.rows(1):
        if not p.edges:
            continue
        d, h = p.degree(), p.degree(1)
        key = tuple(sorted((d, h)))
        q[d].add(s.var("d19", "square", key), 10)
        w[d].add(s.energy[p.counts], 10)
    for p in s.rows(0):
        d, _e = p.degree(), p.degree(1)
        r[d].add(p.r)
        t[d].add(p.g[1][1])
        label, flip = pair_names(p, 0)
        key = 0, label
        n, m = [h[2] for h in p.counts[1:]]
        if n:
            K[d].add(s.var("four", "norm", key, int(flip)), 9)
            k[d].add(s.var("four", "path_mix", key, int(flip)), 9)
            if m:
                U[d].add(s.var("four", "mix", key), 9)
        B[d].add(s.var("four", "path_norm", key), 9)
    for d in sorted(q):
        K[d].add(s.var("four", "diag", d))
        U[d].add(s.var("four", "diag_mix", min(d, d[::-1])))
    return q, w, r, t, K, U, k, B
