"""Centre-conditioned count moment matrices.
Call after variance19 if second=True. No graph enumeration.
"""

from collections import defaultdict

from model import Form, total
from neighbour_sums import partition as cls

DIRECTIONS = (
    (0, 0, 0, 1, 0),
    (1, 0, 1, -2, 0),
    (1, 0, 0, -1, 0),
    (0, 1, 0, 1, 0),
    (0, 0, 1, -1, 0),
    (1, 0, 1, -1, 0),
    (1, 0, 0, 0, 0),
    (0, 0, 1, 0, 0),
)


def apply(s, second=True, directions=DIRECTIONS):
    degree = sorted({p.degree() for p in s.rows(0)})
    labels = sorted({cls(d) for d in degree})
    raw = defaultdict(list)
    for deficit in (False, True):

        def weight(a, b, deficit=deficit):
            return 10 * a - 9 * b if deficit else b

        r, n, g = (defaultdict(Form) for _ in range(3))
        for p in s.rows(0):
            r[p.degree()].add(weight(p.r, p.g[1][1]))
        for p in s.rows(1):
            if not p.edges:
                continue
            h = cls(p.degree(1)[::-1])
            v = weight(p.r, p.g[1][1])
            n[p.degree(), h].add(v, 10)
            g[0, h, h].add(v, 10)
        for dest in (0, 1):
            for p in s.rows(dest):
                if not p.counts[2][2]:
                    continue
                j = p.cell(2, 3)
                i, h = cls(p.degree()), cls(p.degree(1))
                if i <= h:
                    g[dest, i, h].add(weight(p.counts[2][2] * p.r, p.g[j][j]), 9 + dest)

        def C(d, i, h, cross=False, n=n, deficit=deficit):
            e = d[::-1] if cross else d
            if not n[d, i] or not n[e, h]:
                return Form()
            if not cross and d[0] == 1:
                return n[d, i] if i == h else Form()
            key = min((d, i, h), (e, h, i))
            return 64 * s.var("four", "countmat", deficit, cross, key)

        for d in degree:
            e = d[::-1]
            A = [h for h in labels if n[d, h]]
            B = [h for h in labels if n[e, h]]
            for i in A:
                if d[0] > 1:
                    s.eq.append(total(C(d, i, h) for h in A) - d[0] * n[d, i])
                    for k in range(min(d[0], 4)):
                        s.pos.append(C(d, i, i) - (2 * k + 1) * n[d, i] + (k * (k + 1)) * r[d])
                s.eq.append(total(C(d, i, h, True) for h in B) - d[1] * n[d, i])
                for h in A:
                    if i < h and d[0] > 1:
                        s.pos.append(C(d, i, h))
                if d <= e:
                    for h in B:
                        if d != e or i <= h:
                            s.pos.append(C(d, i, h, True))
            if d > e:
                continue
            # One class from each side is redundant by the fixed degree.
            rows = [(d, i, 0) for i in A[:-1]] + [(e, i, 1) for i in B[:-1]]
            block = [[r[d]] + [n[u, i] for u, i, _ in rows]]
            for u, i, a in rows:
                block.append([n[u, i]] + [C(u, i, h, a != b) for v, h, b in rows])
            if rows:
                s.blocks.append(block)
                raw[d].append(block)
            for c in directions:
                z = total(c[i] * (n[d, i] - n[e, i]) for i in labels)
                z2 = total(
                    (c[i] * c[h]) * (C(d, i, h) + C(e, i, h) - 2 * C(d, i, h, True))
                    for i in labels
                    for h in labels
                )
                if d == e:
                    continue
                for k in range(3):
                    a = z2 + (k * (k + 1)) * r[d]
                    b = (2 * k + 1) * z
                    s.pos.extend([a + b, a - b])
        for dest in (0, 1):
            for i in labels:
                for h in labels:
                    if i <= h:
                        s.eq.append(g[dest, i, h] - total(C(d, i, h, bool(dest)) for d in degree))
    if second:
        for d, (G, H) in sorted(raw.items()):
            # Ten times the unweighted Gram, extended by t_i.
            block = [[9 * x + y for x, y in zip(row, col)] for row, col in zip(G, H)]
            for j, row in enumerate(block):
                row.append(10 * G[0][j])
            block.append([10 * x for x in G[0]] + [20 * s.var("d19", "half_second", d)])
            s.blocks.append(block)
