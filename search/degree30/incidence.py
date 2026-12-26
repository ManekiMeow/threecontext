"""Incidence sums and signed frame columns. No new variables.
Call apply(s, G, N) after twice, adjacent_mass, coupled and edge_commutator.
"""

from coupled import pair_names
from curvature import tables
from model import Form, total


def quad(g, x):
    return total(a * b * g[i][j] for i, a in enumerate(x) for j, b in enumerate(x))


def twice(s, d, i, j):
    if d > d[::-1]:
        d = d[::-1]
        i, j = 1 + ((i - 1) ^ 1), 1 + ((j - 1) ^ 1)
    return s.var("twice", d, tuple(sorted((i, j))))


def apply(s, G, N):
    # All aggregate moments below use the average over the six
    # context permutations of the *sum* over root vertices.
    q, w, r, t, K, U, *_ = tables(s)
    B, C, a, b, c, d, e = (Form() for _ in range(7))
    residual = {z: 10 * r[z] - 9 * t[z] for z in G}
    for p in s.rows(0):
        m = p.counts[1][2]
        B.add(p.inner([2], p.proj(0, 1)), 9 * m)
        C.add(p.inner([2], p.proj(0, 2)), 9 * m)
    for p in s.rows(1):
        h, j = p.degree(), p.degree(1)
        if p.edges:
            key = tuple(sorted((h, j)))
            prod = 2 * s.var("d19", "half_product", key)
            cov = 100 * p.r - 90 * (p.g[1][1] + p.g[2][2]) + 81 * prod
            residual[h].add(cov, -1)
            continue
        label, _ = pair_names(p, 1)
        prod = 2 * s.var("four", "product", (1, label))
        m = p.counts[2][2]
        a.add(p.inner([2], p.proj(0, 2)), 10 * m)
        b.add(prod, m)
        c.add(prod, m * m)
    for h in G:
        j = h[::-1]
        B.add(w[h], h[0])
        C.add(w[j], h[0])
        d.add(t[h], h[0])
        e.add(twice(s, h, 5, 6))
    # d = ||N_B||^2; B = ||A N_B||^2; a = <A N_B,A N_C>.
    # C = ||C N_B||^2; e = <C N_B,B N_C>.
    # b = <m r,r>, c = ||m r||^2 on nonedges.
    for h in G:
        s.eq.append(G[h][1][4] - twice(s, h, 1, 3))
        # Sum S^2 nonedge entry bounds by root degree. Edge bounds are
        # stronger before aggregation, see early_apply().
        s.pos.append(residual[h] - quad(N[h], (4, -9, -4, -4, 4)))
    # Append the m r column on nonedges, keeping the sum V+z.
    g = [[total(M[i][j] for M in N.values()) for j in range(5)] for i in range(5)]
    block = [row[:3] + [row[3] + row[4]] for row in g]
    block = block[:3] + [[x + y for x, y in zip(block[3], block[4])]]
    last = [a, b, -1 * e, a]
    s.blocks.append([row + [v] for row, v in zip(block, last)] + [last + [c]])
    # Residual projection for both signs.
    u = total(M[1][2] for M in G.values())
    v = total(M[1][3] for M in G.values())
    for z in (1, -1):
        D = d - B - z * a
        W = 10 * total(q[h] - K[h] - z * U[h] for h in G)
        x = u + z * v
        s.blocks.append([[D, 3 * x], [3 * x, W]])
    # f = sqrt(p_i) g_i, f' = f - p_i psi, P2 = sum p_i^2.
    # Gram of (I-A)(N_B+N_C), f', S f scaled by 10.
    p2 = 2 * total(s.var("d19", "half_second", min(h, h[::-1])) for h in G)
    D = d - B - a
    z = 40 * (u + v)
    H = 40 * total(w.values()) - 10 * s.one - 3 * p2
    s.blocks.append(
        [[20 * D, Form(), z], [Form(), 10 * s.one - p2, H], [z, H, 10 * s.one - 9 * p2]]
    )
    return B, a, C, d, e, b, c
