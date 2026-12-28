"""Gram coupling all four two-edge path sums to the projected lists at the root."""

from itertools import product

from unequal import Form


def label(d):
    return tuple(int(k >= 4) for k in d)


def matrix(s, o):
    a, b, c = o
    views = [s.views[o], s.views[a, c, b]]
    groups = sorted(
        {(k, label(p.degree(1))) for k, v in enumerate(views) for p in v.rows(1) if p.edges}
    )
    G = [[Form() for _ in range(10 + 2 * len(groups))] for _ in range(10 + 2 * len(groups))]

    def count(k, d):
        return 10 + 2 * groups.index((k, label(d)))

    def put(j, entries, factor):
        for i, val in enumerate(entries):
            G[i][j].add(val, factor)

    # Root columns: state, event, P_B f_i, P_C f_i, P_C S_B(i), P_B S_C(i).
    v = views[0]
    for p in v.rows(0):
        t = p.g[1][1]
        z = Form()
        h, k = (p.inner(p.proj(0, j), p.proj(0, j)) for j in (1, 2))
        put(0, [10 * p.r], a)
        put(1, [t, t], a)
        put(2, [t, h, h], a)
        put(3, [t, k, z, k], a)
        # Terminal event in A, including the root itself.
        first = [t, t, h, k, z, z]
        second = [p.g[2][2], z]
        second.extend(p.inner(p.proj(0, j), [2]) for j in (1, 2))
        second.extend(p.inner(p.neighbours(j), p.proj(1, 3 - j)) for j in (1, 2))
        for r in range(2):
            put(6 + 2 * r, first, a * p.degree()[r])
            put(6 + 2 * r, second, a * (a - 1) * p.counts[r + 1][2])
    for d in sorted({p.degree() for p in v.rows(0)}):
        for i, j, name in [(2, 4, (1, 3)), (3, 5, (2, 4)), (4, 5, (5, 6))]:
            G[i][j].add(Form({s.ids[o, "twice", d, name]: 1}), a)

    for r, view in enumerate(views):
        mul = a * view.context_sizes[1]
        for p in view.rows(1):
            t, u, x, z = p.g[1][1], p.g[2][2], p.g[1][2], Form()
            if p.edges:
                # An incident event contributes its class count and its event vector.
                j = count(r, p.degree(1))
                m, n = (p.inner([0], p.neighbours(k)) for k in (1, 2))
                w = p.inner(p.neighbours(1), p.proj(1, 2))
                G[0][4 + r].add(u, mul)
                G[4 + r][4 + r].add(w, mul)
                put(j, [10 * p.r, t, t, t, m, n] if not r else [10 * p.r, t, t, t, n, m], mul)
                put(j + 1, [u, x, x, z, w, z] if not r else [u, x, z, x, z, w], mul)
            else:
                # Terminal event in B (r=0) or C (r=1), via the opposite list.
                f = p.counts[2][2]
                if f:
                    q = p.inner(p.proj(0, 2), [2])
                    w = p.inner(p.neighbours(1), p.proj(1, 2))
                    h = p.inner(p.neighbours(2), [2])
                    put(9 - 2 * r, [u, z, z, q, w, h] if not r else [u, z, q, z, h, w], mul * f)

    # Two intermediate events y,z have as many possible roots as common A neighbors.
    def terms(p, k, j, cross):
        d = p.degree(j)
        idx = count(k, d[::-1] if cross else d)
        yield idx, [0]
        yield idx + 1, [j + 1]
        for q, side in enumerate((2, 1 - j) if cross else (1, 2)):
            yield (
                6 + 2 * k + q,
                [t for t, (u, bits) in enumerate(p.cells, 3) if u == side and bits & (1 << j)],
            )

    def add(p, left, right, factor):
        for (i, x), (j, y) in product(left, right):
            if i <= j:
                G[i][j].add(p.inner(x, y), factor)

    for r, q in product(range(2), repeat=2):
        x, y = (b, c)[r], (b, c)[q]
        cross = int(r != q)
        view = s.views[x, y, a] if cross else s.views[x, a, (c, b)[r]]
        for p in view.rows(cross):
            if not cross:
                left = list(terms(p, r, 0, False))
                add(p, left, left, x * p.degree()[0])
            m = p.counts[1 + cross][2]
            if m:
                assert not p.edges
                add(p, terms(p, r, 0, cross), terms(p, q, 1, cross), x * (y - 1 + cross) * m)
    for i, row in enumerate(G):
        for j in range(i):
            row[j] = G[j][i]
    return groups, G


def apply(s):
    """Use after unequal.build(..., twice=True)."""
    for o in sorted(s.views):
        if o[1] <= o[2]:
            s.blocks.append(matrix(s, o)[1])
