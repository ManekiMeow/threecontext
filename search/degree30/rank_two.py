"""Additional moment constraints if S^3=S, where S=2E on the state complement."""

import d19
import rootwords
import sign_kernel
from coupled import pair_names
from curvature import tables
from model import Form, total


def cap(d, enhanced=False):
    """Note 121 gives 10p <= 10/33 or 5/6 if the smaller degree is 1 or 2."""
    a, b = d19.cap(d, enhanced)
    if min(d) >= 3:
        return a, b
    u, v = (10, 33) if min(d) == 1 else (5, 6)
    return (u, v) if a * v > u * b else (a, b)


def words(s, entry):
    q, w, r, t, *_ = tables(s)
    for d in sorted(q):
        if d > d[::-1]:
            continue
        # Test S^3=S after any word of length at most three, removing the state.
        for z in rootwords.words(3):

            def power(n):
                return total(
                    c * (10 * entry(d, z[::-1] + x) - t[d]) for x, c in sign_kernel.power(n)
                )

            s.eq.append(power(3) - power(1))

        # 6p <= q_B+q_C <= 1-3p. Multiply by 1, 10p and cap-10p.
        a = q[d] + q[d[::-1]]
        b = w[d] + w[d[::-1]]
        h = 2 * s.var("d19", "half_second", d)
        u, v = cap(d, True)
        lo, hi = 10 * a - 6 * t[d], 10 * r[d] - 3 * t[d] - 10 * a
        lo_p, hi_p = 10 * b - 6 * h, 10 * t[d] - 3 * h - 10 * b
        s.pos.extend([lo, hi, lo_p, hi_p, u * lo - v * lo_p, u * hi - v * hi_p])


def charges(s):
    """100 times [delta_i delta_j] and [|S_ij|^2], including the profile indicator."""
    z = Form()
    for dest in (0, 1):
        for p in s.rows(dest):
            d, e = p.degree(), p.degree(1)
            key = tuple(sorted((d, e)))
            if p.edges:
                prod = 2 * s.var("d19", "half_product", key)
                norm = s.var("d19", "square", key)
                entry = p.g[1][2]
                j = 100 * norm - 60 * entry + 9 * prod
                sort = "edge"
            else:
                label, flip = pair_names(p, dest)
                key = dest, label
                prod = 2 * s.var("four", "product", key)
                n = p.counts[1 + dest][2]
                m = 0 if dest else p.counts[2][2]
                nd = label[0]
                selfdual = not dest and n == m and tuple(sorted((d[::-1], e[::-1]))) == nd
                u = s.var("four", "norm", key, int(flip)) if n else z
                v = s.var("four", "norm", key, int(not flip and not selfdual)) if m else z
                g = s.var("four", "mix", key) if n and m else z
                x = p.inner([2], p.proj(0, 1 + dest))
                if not dest:
                    x = x + p.inner([2], p.proj(0, 2))
                j = 400 * (u + v + 2 * g) - 120 * x + 9 * prod
                sort = "other" if dest else "same"
            h = 100 * p.r - 90 * (p.g[1][1] + p.g[2][2]) + 81 * prod
            yield sort, key, d, h, j
    q, w, r, t, K, U, k, B = tables(s)
    for d in q:
        if d > d[::-1]:
            continue
        dr = d[::-1]
        Q = q[d] + q[dr]
        W = w[d] + w[dr]
        H = 2 * s.var("d19", "half_second", d)
        Y = s.var("four", "diag", d) + s.var("four", "diag", dr) + 2 * s.var("four", "diag_mix", d)
        j = 400 * Y - 400 * Q - 120 * W + 100 * r[d] + 60 * t[d] + 9 * H
        h = 100 * r[d] - 180 * t[d] + 81 * H
        yield "self", d, d, h, j


def apply(s):
    D, C, Q = [32 * s.var("four", "sum", name) for name in "DCQ"]
    X = 32 * s.var("four", "fifth")
    e = s.one
    # tr(S^2), tr(S^4), tr(S^5) = 2, 2, 0.
    s.eq.extend([Q - 20 * e, 16 * (D + 2 * C) - 310 * e, 320 * X - 720 * e])
    seen = set()
    for kind, key, _, h, j in charges(s):
        if (kind, key) in seen:
            continue
        seen.add((kind, key))
        s.pos.append(h - j)
    for dest in [0, 1]:
        for p in s.rows(dest):
            u, v = cap(p.degree(), True)
            if min(p.degree()) >= 3:
                continue
            s.pos.append(u * p.r - v * p.g[1][1])
            if p.edges:
                key = tuple(sorted((p.degree(), p.degree(1))))
                z = s.var("d19", "square", key)
                q = 2 * s.var("d19", "half_product", key)
                s.pos.extend([u * z - v * s.energy[p.counts], u * p.g[2][2] - v * q])
