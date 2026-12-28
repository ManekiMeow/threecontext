"""Simultaneous ordinary and simplex Grams for two sides of one neighbourhood.

Call after joint.extend. For paths=True also run joint_scatter.apply(s,flow=True).
See JOINT_SIMPLEX.md for the two sets of columns and the four balances.
"""

from collections import defaultdict
from math import lcm

from joint_swapped import clip, swap_key
from unequal import Form, total


def fixed(p):
    return [[0], [1], p.neighbours(1), p.neighbours(2), p.proj(0, 1), p.proj(0, 2)]


def gram(s, out, key, columns, entry):
    rows = [[Form() for _ in columns] for _ in columns]
    for i, u in enumerate(columns):
        for j in range(i, len(columns)):
            rows[j][i] = rows[i][j] = entry(u, columns[j])
    out[key] = (columns, rows)
    s.blocks.append(rows)


def balance(s, o, i, j):
    """Expand the two factors first at distinct ordered marks in B."""
    a, b, c = o
    result = Form()
    for p in s.views[b, a, c].rows(0):
        m = p.counts[1][2]
        if m:
            y = p.proj(0, 1) if i else p.neighbours(1)
            z = (
                p.proj(1, 2)
                if j
                else [q for q, (k, t) in enumerate(p.cells, 3) if k == 2 and t & 2]
            )
            result.add(p.inner(y, z), b * (b - 1) * m)
    return result


def gather(s, o, paths):
    a, b, c = o
    base = defaultdict(lambda: [[Form() for _ in range(6)] for _ in range(6)])
    groups = defaultdict(lambda: defaultdict(lambda: [Form() for _ in range(8)]))
    partial = defaultdict(set)
    for side, order, n in ((0, o, a - 1), (1, (a, c, b), c)):
        v = s.views[order]
        for p in v.rows(side):
            d = p.degree()[::-1] if side else p.degree()
            if not side:
                F = fixed(p)
                for i, u in enumerate(F):
                    for j, z in enumerate(F):
                        base[d][i][j].add(p.inner(u, z))
            h = p.counts[side + 1][2]
            if not h:
                continue
            row = groups[d][side, h]
            # State, x, S, T, P_B f_x, P_C f_x. A C-partner with h>0
            # is orthogonal to x and outside T.
            row[0].add(p.g[2][2], n)
            row[2].add(p.inner([2], p.neighbours(1 + side)), n)
            row[4].add(p.inner([2], p.proj(0, 1 + side)), n)
            if not side:
                for k in (3, 5):
                    row[k].add(p.inner([2], F[k]), n)
            if paths:
                partial[clip(d), side, h].add((d, swap_key(p, side)))
    # The swap and scatter moments use clipped root degrees. Split only
    # when several exact root classes share a clipped one.
    for (low, side, h), keys in sorted(partial.items()):
        order = (a, c, b) if side else o
        n = c if side else a - 1
        ds = sorted({d for d, _ in keys})
        for i, kind in enumerate(("norm", "energy"), 6):
            if i == 7 and h == 1:
                for d in ds:
                    groups[d][side, h][7] = groups[d][side, h][6]
                continue
            names = [
                ("swap", order, side, k, kind) if i == 6 else ("scatter", o, side, k, True, kind)
                for k in sorted({k for _, k in keys})
            ]
            summation = n * total(Form({s.ids[name]: 1}) for name in names)
            if len(ds) == 1:
                groups[ds[0]][side, h][i] = summation
            else:
                for d in ds:
                    val = s.var("simplex", o, d, side, h, kind)
                    groups[d][side, h][i] = val
                    summation.add(val, -1)
                    s.pos.append(val)
                s.eq.append(summation)
    root_e = defaultdict(Form)
    if paths:
        v = s.views[b, a, c]
        for p in v.rows(1):
            if p.edges:
                root_e[p.degree(1)].add(v.energy[p.counts], b)
    return base, groups, root_e


def order(s, o, out, paths):
    a, _, _ = o
    types = range(2 if paths else 1)
    eq = {(i, j): balance(s, o, i, j) for i in types for j in types}
    base, groups, root_e = gather(s, o, paths)
    for d, F in sorted(base.items()):
        m = d[0]
        G = groups[d]
        keys = sorted(G)
        den = lcm(*range(1, m + 1))
        cross = {}
        for t, h in keys:
            for u, k in keys:
                if t or not u or h + k > m:
                    continue
                for i, j in eq:
                    w = s.var("simplex", o, d, h, k, i, j)
                    cross[h, k, i, j] = w
                    eq[i, j].add(w, -a * (1 if i else h) * (1 if j else k))

        def product(v, w, standard):
            t, h, i = v
            u, k, j = w
            if t != u:
                assert t == 0
                x = cross.get((h, k, i, j), Form())
                return -den * x if standard else x
            if h != k:
                return Form()
            r = G[t, h]
            x = r[(0, 2, 6)[i + j]]
            if not standard:
                return x
            if i and j:
                return den * (m * r[7] - r[6])
            return (den // h * (m - h)) * x

        def basic(v, w):
            if isinstance(v, int):
                return F[v][w] if isinstance(w, int) else G[w[:2]][v]
            return product(v, w, False)

        def regular(v, w):
            if isinstance(v, int):
                if isinstance(w, int):
                    return (den * (m - 1)) * F[v][w]
                return (den // w[1] * (m - w[1])) * G[w[:2]][v]
            return product(v, w, True)

        ordinary = [(t, h, 0) for t, h in keys]
        gram(s, out, (o, d, "base"), list(range(6)) + ordinary, basic)
        if m > 1:
            gram(s, out, (o, d, "simplex"), [2, 4] + [v for v in ordinary if v[1] < m], regular)
        if not paths:
            continue

        def lifted(v, w):
            if isinstance(v, int):
                if isinstance(w, int):
                    return F[v][w] - F[1][1]
                return G[w[:2]][(0, 2, 6)[v // 2 + w[2]]]
            return product(v, w, False)

        def spread(v, w):
            if isinstance(v, int):
                if isinstance(w, int):
                    return den * ((m - 1) * F[2][2] - m * root_e[d] + F[1][1])
                if w[2]:
                    r = G[w[:2]]
                    return den * (m * r[7] - r[6])
                return regular(v, w)
            return product(v, w, True)

        full = [(t, h, i) for t, h in keys for i in (0, 1)]
        gram(s, out, (o, d, "paths"), [0, 2] + full, lifted)
        if m > 1:
            gram(s, out, (o, d, "spread"), [2] + [v for v in full if v[1] < m or v[2]], spread)
    s.eq.extend(eq.values())


def apply(s, *, paths=True):
    out = {}
    for o in s.views:
        order(s, o, out, paths)
    return out
