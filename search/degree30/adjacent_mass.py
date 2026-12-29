"""Variance of sums of neighbouring probabilities. All quantities scaled by 10."""

from collections import defaultdict

from coupled import pair_names
from model import Form


def apply(s):
    q, w, y, r, t, H, m, mm, mz = (defaultdict(Form) for _ in range(9))
    YY = [Form(), Form()]

    for dest in [0, 1]:
        for p in s.rows(dest):
            d, e = p.degree(), p.degree(1)
            if p.edges:
                key = tuple(sorted((d, e)))
                m[d].add(p.g[2][2], 10)
                q[d].add(s.var("d19", "square", key), 10)
                w[d].add(s.energy[p.counts], 10)
                y[d].add(s.var("d19", "half_product", key), 20)
                continue
            if not dest:
                r[d].add(p.r)
                t[d].add(p.g[1][1])
            label, _ = pair_names(p, dest)
            key = dest, label
            prod = 2 * s.var("four", "product", key)
            c = p.counts[dest + 1][2]
            YY[dest].add(prod, (9 + dest) * c)
    for d in sorted(q):
        e = d[::-1]
        H[d] = 2 * s.var("d19", "half_second", min(d, e))
        mm[d] = 64 * s.var("four", "mass2", d)
        mz[d] = 64 * s.var("four", "mass_mix", min(d, e))
        YY[0].add(H[d], d[0]).add(mm[d], -1)
        YY[1].add(mz[d], -1)
    s.eq.extend(YY)
    for d in sorted(q):
        e = d[::-1]
        if d > e:
            continue

        # 1,t,m,n,q,q'
        def M(i, same):
            return 8 * s.var("four", "qm", i, same)

        a, b, c, f = M(d, 1), M(d, 0), M(e, 0), M(e, 1)
        F = s.var("four", "diag_mix", d)
        G = s.var("four", "diag", d)
        J = s.var("four", "diag", e)
        h, l = d
        mat = [
            [r[d], t[d], m[d], m[e], q[d], q[e]],
            [t[d], H[d], y[d], y[e], w[d], w[e]],
            [m[d], y[d], mm[d], mz[d], a, c],
            [m[e], y[e], mz[d], mm[e], b, f],
            [q[d], w[d], a, b, G, F],
            [q[e], w[e], c, f, F, J],
        ]
        s.blocks.append(mat)
        s.pos.extend(
            [
                a - t[d],
                f - t[d],
                10 * (r[d] - q[d] - q[e]) - m[d] - m[e] + a + b + c + f - t[d],
            ]
        )
        # deficits 10*d - 9m in [0,10]; all q and residual are nonnegative.
        for i, j, z, g in [(d, e, a, c), (e, d, f, b)][: 1 if d == e else 2]:
            k = i[0]
            s.pos.append(
                90 * (2 * k - 1) * m[i] - 81 * mm[i] - 100 * k * (k - 1) * r[i]
            )
            for R, T in [(q[i], z), (q[j], g), (r[i] - q[i] - q[j], m[i] - z - g)]:
                s.pos.extend([10 * k * R - 9 * T, 9 * T - 10 * (k - 1) * R])
        for a1 in (h, h - 1):
            s.pos.extend(
                [
                    100 * a1 * l * r[d] - 90 * (l * m[d] + a1 * m[e]) + 81 * mz[d]
                    if a1 == h
                    else 90 * (l * m[d] + a1 * m[e]) - 81 * mz[d] - 100 * a1 * l * r[d]
                ]
            )
