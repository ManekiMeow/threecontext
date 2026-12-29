"""Upper endpoint moment equations. Use after curvature, coupled, wedges."""

from curvature import tables
from model import Form


def apply(s):
    q, w, r, t, K, U, k, B = tables(s)
    known = len(s.ids)
    D, C, Q = [32 * s.var("four", "sum", c) for c in "DCQ"]
    s.eq.extend([4 * Q - 81 * s.one, 64 * D - 51 * s.one, 64 * C - 585 * s.one])
    for d in sorted(q):
        e = d[::-1]
        a, b = d
        # J,H,L in units of 20.
        J = 20 * (q[d] + q[e]) - 10 * r[d] - 3 * t[d]
        L = 20 * (q[d] - q[e])
        H = 20 * r[d] - 18 * t[d]
        p = 2 * t[d]
        o = 20 * r[d]
        C = s.var("four", "C", d)
        s.eq.extend(
            [
                64 * 20 * K[d] - 4 * o - 60 * p - 30 * J - 20 * L - 5 * H,
                32 * 20 * C - 2 * o - 30 * p + 5 * J - L,
            ]
        )
        # k = offdiag Re (4E²)_{AA} Pi_B, so k+q-.9w equals Re H M_B
        s.eq.append(8 * (20 * k[d] + 20 * q[d] - 18 * w[d]) - 2 * H - J - 2 * L)
        # tests from compressing 9 psi + 4 E² to B neighbours, C nonneighbours
        s.pos.extend(
            [
                32 * 20 * a * q[d] - 288 * p - 3 * H - 24 * J - 6 * L,
                512 * 20 * (10 - b) * C - 4608 * p - 27 * H - 18 * L,
            ]
        )
        # H^2, HJ, HL etc all determined by diagonal data. J>=0, H>=J, L²=5j(δ−j)
        if d > e:
            continue
        X = s.var("four", "X", d)
        s.eq.extend(
            [
                64 * 20 * U[d] - 4 * o - 60 * p - 10 * J + 5 * H,
                128 * 20 * X + 4 * o - 132 * p + H - 14 * J,
            ]
        )
        u = 2 * s.var("d19", "half_second", d)
        H2 = 400 * r[d] - 720 * t[d] + 324 * u
        s.eq.append(4 * (400 * B[d] + H2) - 20 * (3 * H - 2 * J))
        G = s.var("four", "diag", d)
        F = s.var("four", "diag", e)
        M = s.var("four", "diag_mix", d)
        L2 = 400 * (G + F - 2 * M)
        tJ = 20 * (w[d] + w[e]) - 10 * t[d] - 3 * u
        JH = 20 * J - 18 * tJ
        J2 = (
            400 * (G + F + 2 * M)
            + 100 * r[d]
            + 60 * t[d]
            + 9 * u
            - 400 * (q[d] + q[e])
            - 120 * (w[d] + w[e])
        )
        s.eq.append(L2 + 5 * (J2 - JH))
        # squared norm of the trine component: 1-p - (4H+8J)/3 >= 0
        s.pos.extend(
            [J, H - J, 3 * (o - p) - 4 * H - 8 * J, 60 * J - 4 * JH - 8 * J2 - 6 * tJ]
        )
    assert len(s.ids) == known


def pair(s):
    from coupled import pair_names

    seen = set()
    z = Form()
    known = len(s.ids)
    for p in s.rows(0):
        label, flip = pair_names(p, 0)
        key = 0, label
        if key in seen:
            continue
        seen.add(key)
        d, e = p.degree(), p.degree(1)
        n, m = p.counts[1][2], p.counts[2][2]
        nd = label[0]
        selfdual = n == m and tuple(sorted((d[::-1], e[::-1]))) == nd
        i, j = int(flip), int(not flip and not selfdual)
        a = s.var("four", "path_mix", key, i) if n else z
        b = s.var("four", "path_mix", key, j) if m else z
        H = s.var("four", "path_norm", key)
        prod = 2 * s.var("four", "product", key)
        h = p.inner(p.proj(0, 1), p.proj(1, 2))
        k = p.inner(p.proj(0, 2), p.proj(1, 1))
        l, v = p.g[1][1], p.g[2][2]
        A = 40 * (h + k) - 9 * prod
        DD = 100 * p.r - 90 * (l + v) + 81 * prod
        u = s.var("four", "norm", key, i) if n else z
        v = s.var("four", "norm", key, j) if m else z
        g = s.var("four", "mix", key) if n and m else z
        x = p.inner([2], p.proj(0, 1))
        y = p.inner([2], p.proj(0, 2))
        s.eq.append(
            400 * (u + v - 2 * g)
            + 500 * H
            - 2000 * (a + b)
            + 30 * A
            + 2000 * (u + v + 2 * g)
            - 600 * (x + y)
            + 45 * prod
            - 5 * DD
        )
    assert len(s.ids) == known
