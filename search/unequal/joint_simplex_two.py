"""Balances for the two-sided simplex Grams, in all sizes and degrees.

Use after joint_simplex.apply. Pass its returned blocks to add the two
projection Grams as well as the linear equations.
"""

from collections import defaultdict

from joint_swapped import clip, swap_key
from unequal import Form, total


def products(s, o, paths):
    a, b, c = o
    view = s.views[o]
    seen = set()
    rows = defaultdict(lambda: [Form(), Form(), Form()])
    mixtures = defaultdict(Form)
    for p in view.rows(0):
        h = p.counts[1][2]
        if not h:
            continue
        d = p.degree()
        v = rows[d, h]
        t = p.inner([2], p.neighbours(2))
        v[0].add(p.g[2][2] - t, a - 1)
        if not paths:
            continue
        v[1].add(p.inner(p.proj(1, 2), p.neighbours(1)), a - 1)
        v[2].add(p.inner([2], p.neighbours(1)), a - 1)
        if p.counts[2][2]:
            e, (k, l), f = swap_key(p, 0)
            key = min((o, (e, (k, l), f)), ((a, c, b), (e[::-1], (l, k), f[::-1])))
            if (e, (k, l), f) not in seen:
                seen.add((e, (k, l), f))
                mixtures[f, h].add(s.var("swap", key[0], 0, key[1], "mix"), a - 1)
    return rows, mixtures


def lift(s, o, d, g, blocks, out):
    base_labels, base = blocks[o, d, "base"]
    labels, paths = blocks[o, d, "paths"]
    T, A, _ = s.incidence_parts[o, d]
    p = T[0][0]

    # The original path columns are psi-x, S-x and the grouped vectors.
    def mixed(label):
        if label == 0:
            return T[2][2] - p
        if label == 2:
            return -1 * p
        side, h, i = label
        if side:
            return Form()
        if i:
            return 10 * (paths[0][labels.index(label)] - g[h, 1, 0])
        return 10 * base[3][base_labels.index(label)]

    x = [mixed(v) for v in labels]
    big = [[T[2][2] - p] + x]
    big.extend([[x[j]] + [10 * y for y in row] for j, row in enumerate(paths)])
    s.blocks.append(big)
    out[o, d, "extended"] = (["T"] + list(labels), big)

    ids = [i for i, v in enumerate(labels) if not i or (i > 1 and not v[0])]

    def cp(i):
        if i == 0:
            return T[1][1]
        _, h, j = labels[i]
        return 10 * g[h, j, 1]

    sub = [
        [A[2][2] - p, A[2][5]] + [x[i] for i in ids],
        [A[2][5], A[5][5]] + [cp(i) for i in ids],
    ]
    sub.extend([[x[i], cp(i)] + [10 * paths[i][j] for j in ids] for i in ids])
    s.blocks.append(sub)
    out[o, d, "projected"] = (["AT", "ACS"] + [labels[i] for i in ids], sub)


def apply(s, blocks=None, *, paths=True, maximal=True):
    """No new variables. With maximal=False use only identities not requiring C0=T."""
    old = len(s.ids)
    cross = defaultdict(lambda: defaultdict(Form))
    for name, i in s.ids.items():
        if len(name) != 7 or name[0] != "simplex":
            continue
        _, o, d, h, _, u, v = name
        if paths or not (u or v):
            cross[o, d][h, u, v].add(Form({i: 1}))
    out = {}
    for o, view in s.views.items():
        rows, mixtures = products(s, o, paths)
        for (d, h), (w, z, m) in sorted(rows.items()):
            g = cross[o, d]
            if maximal:
                s.eq.append(w - g[h, 0, 0])
            if not paths:
                continue
            s.eq.append(z - g[h, 0, 1])
            if maximal:
                mixtures[clip(d), h].add(g[h, 1, 0] - m)
        if maximal:
            s.eq.extend(mixtures.values())
        if not paths:
            continue
        for d in sorted({p.degree() for p in view.rows(0)}):
            T, A, _ = s.incidence_parts[o, d]
            g = cross[o, d]
            x, y = [10 * total(g[h, 1, j] for h in range(1, d[0] + 1)) for j in [0, 1]]
            if maximal:
                s.eq.append(x - T[1][1] + A[1][2])
            s.eq.append(y - A[1][5])
            if blocks is not None and maximal:
                lift(s, o, d, g, blocks, out)
    if old != len(s.ids):
        raise ValueError("Missing prior variables")
    return out
