"""Gram closure under a second projection.

apply(s) uses a symmetric degree model. For named contexts pass the view
with its two non-root contexts exchanged as the second argument.
"""

from collections import defaultdict

from model import Form, total


def apply(s, exchanged=None):
    if exchanged is None and (
        len(set(s.context_sizes)) != 1 or not s.rename_contexts or hasattr(s, "order")
    ):
        raise ValueError("Provide the exchanged view for named contexts")
    for d in sorted({p.degree() for p in s.rows(0)}):
        if exchanged is not None or d <= d[::-1]:
            root(s, d, exchanged)


def arrow(s, top, vals):
    vals = list(vals)
    g = [row + [w[i] for w in vals] for i, row in enumerate(top)]
    g.extend(
        v[:-1] + [z[-1] if i == j else Form() for j, z in enumerate(vals)]
        for i, v in enumerate(vals)
    )
    s.blocks.append(g)


def root(s, d, exchanged=None):
    # Leading vectors f_i, S_B, S_C, P_B f_i, P_C f_i,
    # P_C S_B, P_B S_C, P_C P_B f_i, P_B P_C f_i.
    symmetric = exchanged is None and d[0] == d[1]
    partners = s.context_sizes[0] - 1
    output = defaultdict(lambda: [Form() for _ in range(10)])
    top = [[Form() for _ in range(9)] for i in range(9)]
    for p in s.rows(0, d):
        lead = [[1], p.neighbours(1), p.neighbours(2), p.proj(0, 1), p.proj(0, 2)]
        for i, row in enumerate(lead):
            for j, col in enumerate(lead):
                top[i][j].add(p.inner(row, col))
        name = tuple(z[2] for z in p.counts[1:])
        if "focus" in getattr(s, "mode", ()):
            name = tuple(min(2, z) for z in name)
        data = output[name]
        for i, row in enumerate(lead):
            data[i].add(p.inner(row, [2]), partners)
            if i:
                data[i + 4].add(p.inner(row, p.proj(1, 1 + i % 2)), partners)
        data[-1].add(p.g[2][2], partners)

    def aux(i, j):
        key = tuple(sorted((i, j)))
        if symmetric:
            key = min(key, tuple(sorted(1 + ((k - 1) ^ 1) for k in key)))
        return s.var("twice", d, key)

    extra = []
    for a in (1, 2):
        t = d if a == 1 else d[::-1]
        view = s if a == 1 or exchanged is None else exchanged
        rows = list(view.rows(1, t))
        size = s.context_sizes[a]
        h = size * total(p.inner(p.neighbours(1), p.proj(1, 2)) for p in rows if p.edges)
        for i in [a, a + 2]:
            for j in [a, a + 2]:
                value = h if i == j == a else aux(i, j)
                top[i][j + 4] = top[j + 4][i] = top[i + 4][j + 4] = value
        for i in [a, a + 2]:
            for j in [3 - a, 5 - a]:
                top[i + 4][j + 4] = aux(i + 4, j + 4)
        if a == 2 and symmetric:
            continue
        # Omit the unavailable column P_Y P_X f_i for partners in X.
        labels = [0, a, 3 - a, a + 2, 5 - a, a + 4, 7 - a, 9 - a]
        data = defaultdict(lambda: [Form() for _ in range(len(labels) + 1)])
        for p in rows:
            key = (bool(p.edges), p.counts[2][2])
            v = data[key]
            y = p.inner([2], p.proj(0, 2))
            u = p.inner([2], p.neighbours(2))
            vals = (
                p.g[1][2],
                p.inner([2], p.neighbours(1)),
                u,
                p.g[1][2],
                y,
                p.inner(p.neighbours(1), p.proj(1, 2)),
                u,
                y,
                p.g[2][2],
            )
            for z, x in zip(v, vals):
                z.add(x, size)
        extra.append((labels, data))
    output["i"] = [r[0] for r in top] + [top[0][0]]
    arrow(s, top, output.values())
    for labels, data in extra:
        arrow(s, [[top[i][j] for j in labels] for i in labels], data.values())
