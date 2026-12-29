"""Fifth moment and local Gram of the two second projections."""

from d19 import cap
from model import Form, total


def spectral(s, D, C, Q, X, dim):
    z = s.one
    # m_i = 16 tr_{psi^perp} F E^i.
    m = [
        432 * z,
        16 * Q - 312 * z,
        12 * z,
        16 * (D + 2 * C) - 4 * Q - 228 * z,
        160 * X - 16 * (D + 2 * C) + 8 * Q - 207 * z,
    ]

    def pencil(m, n, lo, hi):
        s.blocks.append([[m[i + j] for i in range(n)] for j in range(n)])
        # (x-lo)*(hi-x), lo,hi in twentieths
        s.blocks.append(
            [
                [
                    -400 * m[i + j + 2] + 20 * (hi + lo) * m[i + j + 1] - lo * hi * m[i + j]
                    for i in range(n - 1)
                ]
                for j in range(n - 1)
            ]
        )

    pencil(m, 3, -15 if dim else -30, 11 if dim else 12)
    if dim:
        # t_i = 32 tr E^i. F=1.5+E.
        t = [576 * z, Form(), 2 * m[1]]
        for i in range(2, 5):
            # m_i = (t_{i+1} + (3/2)t_i)/2
            assert all(v % 2 == 0 for v in t[-1].values())
            half = Form({k: v // 2 for k, v in t[-1].items()})
            t.append(2 * m[i] - 3 * half)
        for a, b in [(3, 4), (11, -20)]:
            s.blocks.append([[a * t[i + j] + b * t[i + j + 1] for i in range(3)] for j in range(3)])
        s.pos.append(240 * z - 160 * D - 5 * t[4] - 4 * t[5])
        # Schur complement of the strengthened commutator estimate.
        # O=Q/2+3/8-D-C. tr alpha S^2 (1-S^2)^2 >= 7/144 (4T-16T4)^2/(4T).
        o = 4 * Q + 3 * z - 8 * (D + C)
        # 16D <=22 - (221/270)O - (7/144)(4T-16T4)^2/(4T).
        # multiply by 8640, bottom and off entries scaled separately.
        a = 8640 * (22 * z - 16 * D) - 884 * o
        b = t[2] - 4 * t[4]
        s.blocks.append([[2 * a, 105 * b], [105 * b, 105 * t[2]]])
    return m


def apply(s, D, C, Q, q, w, y, dim=True):
    z = Form()
    totalC = Form()
    totalX = Form()
    for d in sorted(q):
        e = d[::-1]
        if d > e:
            continue
        n = 1 if d == e else 2
        rows = list(s.rows(0, d))
        r = total(p.r for p in rows)
        t = total(p.g[1][1] for p in rows)
        H = 2 * s.var("d19", "half_second", d)
        a, b = cap(d, True)
        h = s.var("four", "C", d)
        k = s.var("four", "C", e)
        wh = s.var("twice", d, (3, 3))
        wk = s.var("twice", d, (3, 3) if d == e else (4, 4))
        x = s.var("four", "X", d)
        wx = s.var("twice", d, (7, 8))
        totalC.add(h + k, 30 * n)
        totalX.add(x, 30 * n)

        # u,v,g-u-v,P_C u,P_B v, sqrt(10 t) psi
        def block(r, t, U, V, h, k, x):
            return [
                [U, z, z, h, z, t],
                [z, V, z, z, k, t],
                [z, z, r - U - V, -1 * h, -1 * k, -1 * t],
                [h, z, -1 * h, h, x, t],
                [z, k, -1 * k, x, k, t],
                [t, t, -1 * t, t, t, 10 * t],
            ]

        M = block(r, t, q[d], q[e], h, k, x)
        W = block(t, H, w[d], w[e], wh, wk, wx)
        s.blocks.append([[a * g - b * f for g, f in zip(row, col)] for row, col in zip(M, W)])
        s.blocks.append(W)
        for j, c, v in [(d, h, wh), (e, k, wk)][:n]:
            # u=P_C P_B g_i.  Vectors u, t_i u, sqrt(10 t_i)(psi-N_C)
            s.blocks.append(
                [
                    [b * c, b * v, b * t],
                    [b * v, a * v, b * H],
                    [b * t, b * H, b * (10 * t - y[j[::-1]])],
                ]
            )
    X = 32 * s.var("four", "fifth")
    s.eq.extend([C - totalC, X - totalX])
    return spectral(s, D, C, Q, X, dim)
