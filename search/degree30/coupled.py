"""Equations for the full fourth moments of a (10,10,10) support.

Call after d19.apply and variance19.apply with enhanced=True. The local
option also requires twice.apply. See exclusions/102-coupled-angles.md.
All auxiliary variables with prefix 'four' are at most one in modulus.
"""

from collections import defaultdict

import pencil
from d19 import cap
from model import Form, total


def pair_names(p, dest):
    """Same-context pair: exchange sides consistently with the ordered degrees."""
    d, e = p.degree(), p.degree(1)
    a = tuple(z[2] for z in p.counts[1 + dest :])
    label = (tuple(sorted((d, e))), a)
    if dest:
        return label, False
    exchange = (tuple(sorted((d[::-1], e[::-1]))), a[::-1])
    return min(label, exchange), exchange < label


def apply(s, *, dim=True, local=True, cap=cap):
    """Set dim=True for the additional dimension-19 constraints."""
    q, w, y, r, t, H, K, U, V, diag = (defaultdict(Form) for _ in range(10))
    # K_d = ||Pi_A Pi_B g_i||^2, U_d=Re Pi_A u . Pi_A v, V_d=||Pi_C Pi_B g_i||^2
    for p in s.rows(1):
        if not p.edges:
            continue
        d, h = p.degree(), p.degree(1)
        key = tuple(sorted((d, h)))
        q[d].add(s.var("d19", "square", key), 10)
        w[d].add(s.energy[p.counts], 10)
        y[d].add(s.var("d19", "half_product", key), 20)
    for p in s.rows(0):
        r[p.degree()].add(p.r)
        t[p.degree()].add(p.g[1][1])
    assert set(r) == set(q)
    Y = {}
    for d in sorted(q):
        e = d[::-1]
        H[d] = 2 * s.var("d19", "half_second", min(d, e))
        Y[0, d] = 10 * t[d] - H[d]
        Y[1, d] = 10 * t[d] - y[d]
        diag[d] = s.var("four", "diag", d)
        g = s.var("four", "diag_mix", min(d, e))
        U[d].add(g)
        K[d].add(diag[d])
    for d in sorted(q):
        e = d[::-1]
        if d > e:
            continue
        g = Form(U[d])  # copy the diagonal before adding off-diagonal terms
        s.blocks.append(
            [
                [r[d], t[d], q[d], q[e]],
                [t[d], H[d], w[d], w[e]],
                [q[d], w[d], diag[d], g],
                [q[e], w[e], g, diag[e]],
            ]
        )
        s.pos.extend([g, q[d] - diag[d] - g, q[e] - diag[e] - g])
    z = Form()
    seen = set()
    for dest in [0, 1]:
        for p in s.rows(dest):
            if p.edges:
                continue
            d, e = p.degree(), p.degree(1)
            label, flip = pair_names(p, dest)
            key = dest, label
            prod = 2 * s.var("four", "product", key)
            Y[dest, d].add(prod, -9 - dest)
            n = p.counts[1 + dest][2]
            m = 0 if dest else p.counts[2][2]
            # Change second coordinate only when the two orders give distinct names.
            nd = label[0]
            selfdual = not dest and n == m and tuple(sorted((d[::-1], e[::-1]))) == nd
            u = s.var("four", "norm", key, int(flip)) if n else z
            v = s.var("four", "norm", key, int(not flip and not selfdual)) if m else z
            g = s.var("four", "mix", key) if n and m else z
            if dest:
                V[d[::-1]].add(u, 10)  # projection through C to B
            else:
                K[d].add(u, 9)
                U[d].add(g, 9)
            if key in seen:
                continue
            seen.add(key)
            a, b = cap(d, True)
            c, h = cap(e, True)
            f, l, j = p.r, p.g[1][1], p.g[2][2]
            s.pos.extend(
                [
                    b * h * prod - a * h * j - c * b * l + a * c * f,
                    a * j - b * prod,
                    c * l - h * prod,
                ]
            )
            R = [s0 for s0, k in enumerate([True, n, m]) if k]
            x = p.inner([2], p.proj(0, 1 + dest))
            w0 = p.inner([2], p.proj(0, 2)) if not dest else z
            if n or m:
                block = [[prod, x, w0], [x, u, g], [w0, g, v]]
                s.blocks.append([[block[i][j0] for j0 in R] for i in R])
            else:
                s.pos.append(prod)
            if n:
                s.pos.append(f - 4 * u)
            if m and not selfdual:
                s.pos.append(f - 4 * v)
    s.eq.extend(Y.values())
    D, C, Q = [32 * s.var("four", "sum", c) for c in "DCQ"]
    s.eq.extend(
        [
            Q - 60 * total(q.values()),
            8 * D - 480 * total(K.values()) + 4 * Q - 3 * s.one,
            C - 60 * total(U.values()),
            C - 60 * total(V.values()),
        ]
    )
    if local:
        for d in sorted(q):
            e = d[::-1]
            # U_d=U_e identically on realizations, K,V can differ.
            if d > e:
                continue
            if d != e:
                s.eq.append(U[d] - U[e])
            s.eq.append(V[d] - s.var("four", "C", d))
            if d != e:
                s.eq.append(V[e] - s.var("four", "C", e))
            # q=norm of u^2, K=projection back, V=projection forward.
            G = [[r[d], q[d], q[e]], [q[d], q[d], z], [q[e], z, q[e]]]
            F = [
                [r[d] + q[d] + q[e], 2 * q[d], 2 * q[e]],
                [2 * q[d], q[d] + K[d] + V[d], U[d]],
                [2 * q[e], U[d], q[e] + K[e] + V[e]],
            ]
            s.blocks.append([[q[d] - K[d], -1 * U[d]], [-1 * U[d], q[e] - K[e]]])
            hi, lo = (41, 15) if dim else (42, 0)
            s.blocks.append(
                [
                    [10 * hi * g + (60 - hi) * t[d] - 200 * f for g, f in zip(row, col)]
                    for row, col in zip(G, F)
                ]
            )
            if dim:
                s.blocks.append(
                    [
                        [200 * f - 10 * lo * g - (60 - lo) * t[d] for g, f in zip(row, col)]
                        for row, col in zip(G, F)
                    ]
                )
    s.pos.append(4 * Q + 3 * s.one - 8 * (D + C))
    s.pos.extend([11 * s.one - 8 * D, 81 * s.one - 4 * Q])
    if dim:
        s.pos.append(2883 * s.one - 82 * Q - 64 * (D + 2 * C))
    else:
        s.pos.append(294 * s.one + 5 * Q - 20 * (D + 2 * C))
    if local:
        pencil.apply(s, D, C, Q, q, w, y, dim)
