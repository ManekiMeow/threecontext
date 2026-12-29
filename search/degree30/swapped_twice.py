"""Gram over k of V_X(j,k), sqrt(t_j) U^X_kj, and grouped sqrt(t_k).
Call after twice.apply(). No new variables. Requires symmetric ten-event model.
"""

from collections import defaultdict

from model import Form, total


def apply(s, medium=False):
    a = Form()
    for p in s.rows(0):
        m = p.counts[1][2]
        a.add(p.inner([2], p.proj(0, 2)), 9 * m)
    for p in s.rows(1):
        if p.edges:
            a.add(s.energy[p.counts], 10 * p.degree()[1])
    deg = sorted({p.degree() for p in s.rows(0)})
    for d in deg:
        edges = [p for p in s.rows(1, d) if p.edges]
        # d lists degree towards X first. In the nonedge profiles the order reverses.
        h = 10 * total(p.inner(p.neighbours(1), p.proj(1, 2)) for p in edges)
        a.add(h, -1)
        k = 1 if d <= d[::-1] else 2
        g, b = [s.var("twice", min(d, d[::-1]), pair) for pair in [(k, k + 2), (k + 2, k + 2)]]
        grouped = defaultdict(lambda: [Form() for _ in range(3)])
        for p in s.rows(1, d[::-1]):
            if p.edges:
                continue
            e = p.degree(1)
            key = (p.counts[2][2], min(4, e[1]), int(medium and e[0] >= 4))
            v = grouped[key]
            v[0].add(p.inner([2], p.neighbours(2)), 10)
            v[1].add(p.inner([2], p.proj(0, 2)), 10)
            v[2].add(p.g[2][2], 10)
        D = list(grouped.values())
        block = [[h, g] + [v[0] for v in D], [g, b] + [v[1] for v in D]]
        block.extend(
            [x, y] + [t if i == j else Form() for i in range(len(D))]
            for j, (x, y, t) in enumerate(D)
        )
        s.blocks.append(block)
    s.eq.append(a)
