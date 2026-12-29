"""Both projections and four cells for the pairs matched by degree-two events."""

from unequal import Form, total


def all_pairs(s, o, size):
    """Eligible unordered pairs in B with a common A contact and C union of fixed size."""
    a, b, c = o
    out = [[Form() for _ in range(8)] for _ in range(8)]
    counts = [Form() for _ in range(3)]
    factor = 5 * b * (b - 1)
    for p in s.views[b, a, c].rows(0):
        m, h = p.counts[1][2], p.counts[2][2]
        if not m or sum(p.counts[2]) != size:
            continue
        union = [[j for j, (side, _) in enumerate(p.cells, 3) if side == k] for k in (1, 2)]
        cols = [
            [0],
            [1, 2],
            p.proj(0, 1) + p.proj(1, 1),
            p.proj(0, 2) + p.proj(1, 2),
            union[0],
            [p.cell(1, 3)],
            union[1],
            [p.cell(2, 3)] if h else [],
        ]
        for j, left in enumerate(cols):
            for k in range(j, 8):
                out[j][k].add(p.inner(left, cols[k]), factor)
                out[k][j] = out[j][k]
        for j, n in enumerate((sum(p.counts[1]), m, h)):
            counts[j].add(p.r, 10 * factor * n)
    return out, counts


def matched(s, o, size):
    """One unordered pair per x in A of ordered degree (2,c-size)."""
    a, b, c = o
    d = 2, c - size
    T, A, _ = s.incidence_parts[o, d]
    v = s.views[o]
    same = list(v.rows(0, d))
    q = 100 * a * total(p.r for p in same)
    x, n, m, l, k, z = [a * T[i][i] for i in range(6)]
    h = a * A[1][1]
    j = a * A[1][5]
    outside = q - m
    # Sums over the A union and intersection, initialized with the center x.
    F = [[Form(w) for w in (q, x, x, Form(), Form(), l, k)] for _ in range(2)]
    for p in same:
        shared = p.counts[1][2]
        if not shared:
            continue
        P = p.g[2][2]
        H = p.neighbours(1)
        vals = [
            10 * p.r,
            P,
            p.inner([2], H),
            p.inner(p.proj(1, 2), H),
            P - p.inner([2], p.neighbours(2)),
            p.inner([2], p.proj(0, 1)),
            p.inner([2], p.proj(0, 2)),
        ]
        for group in F[:shared]:
            for dst, src in zip(group, vals, strict=True):
                dst.add(src, 10 * a * (a - 1))
    (cu, u, un, uz, ud, ul, uk), (ci, i, inn, _, _, il, ik) = F

    # C contacts shared by the two B neighbors. No member touches the A union.
    cw, w, wn, wl = [Form() for _ in range(4)]
    for p in s.views[a, c, b].rows(1, d[::-1]):
        if p.counts[2][2] == 2:
            cw.add(p.r, 100 * a * c)
            w.add(p.g[2][2], 10 * a * c)
            wn.add(p.inner([2], p.neighbours(2)), 10 * a * c)
            wl.add(p.inner([2], p.proj(0, 2)), 10 * a * c)

    zero = Form()
    G = [
        [q, n, n, n, u, i, outside, w, x, x, x],
        [n, h, z, un, inn, n, wn, x, x, zero],
        [h, j, un, inn, n - a * A[1][2], zero, x, a * A[1][3], a * A[1][4]],
        [z, uz, zero, n, wn, zero, a * T[3][5], zero],
        [u, i, ud, zero, x, ul, uk],
        [i, zero, zero, x, il, ik],
        [outside, w, zero, x, zero],
        [w, zero, wl, zero],
        [x, l, k],
        [l, zero],
        [k],
    ]
    full = [[G[min(r, t)][abs(r - t)] for t in range(11)] for r in range(11)]
    return full, [cu, ci, cw]


def rows(s, o):
    c = o[2]
    sizes = {c - p.degree()[1] for p in s.views[o].rows(0) if p.degree()[0] == 2}
    for size in sorted(sizes):
        taken, k = matched(s, o, size)
        pairs, j = all_pairs(s, o, size)
        rest = [[pairs[i][h] - taken[i][h] for h in range(8)] for i in range(8)]
        yield size, taken, k, rest, [u - v for u, v in zip(j, k, strict=True)]


def deficits(o, size, block, counts):
    a, b, c = o
    q, n, _, _, u, i, d, w = [block[j][j] for j in range(8)]
    cu, ci, cw = counts
    yield 2 * q - 9 * n
    yield (b - 11) * q + 9 * n
    yield ci - 9 * i
    yield cu - ci - 9 * (u - i)
    yield (a - 9) * q - cu + 9 * u
    yield cw - 9 * w
    yield size * q - cw - 9 * (d - w)
    yield (c - size - 9) * q + 9 * d
    yield n - 8 * block[2][3]
    yield (b - 11) * q + (19 - b) * n - 8 * block[2][3]


def apply(s):
    """Use after joint.extend for maximal extensions with distinct B lists in A."""
    for o in sorted(s.views):
        for size, taken, j, rest, k in rows(s, o):
            s.blocks.extend([taken, rest])
            s.pos.extend(deficits(o, size, taken, j))
            s.pos.extend(deficits(o, size, rest, k))
