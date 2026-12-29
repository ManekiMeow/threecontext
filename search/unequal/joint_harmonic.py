"""Gram tests from signed matchings on the intermediate contexts.

Uses only moments already in joint.extend, or its unequal two-root core
and joint_spectral. See JOINT_HARMONIC.md.
"""

from collections import defaultdict
from functools import cache
from math import comb, factorial

from joint_spectral import pair, root
from joint_terminal_projection import _diagonal, _entries
from unequal import Form


@cache
def kernel(j, n, d, e, h):
    """Sum over unordered j-matchings. Each edge must cut both sets."""
    if min(d, e, n - d, n - e) < j:
        return 0
    return sum(
        (-1) ** (j - r)
        * comb(h, r)
        * comb(n - d - e + h, r)
        * factorial(r)
        * comb(d - h, j - r)
        * comb(e - h, j - r)
        * factorial(j - r)
        for r in range(j + 1)
    )


def apply(s, *, levels=(1, 2), mode="degree", mixed=((1, 1),), removed=True, scalar=True):
    """Reuse the terminal projection columns. Return all labels for exact controls."""
    if mode not in ("context", "degree", "full"):
        raise ValueError(mode)
    old = len(s.ids)
    output = {}

    def label(x, d):
        return (x,) + d[: {"context": 0, "degree": 1, "full": 2}[mode]]

    for o in s.views:
        a, b, c = o
        if a > c:
            continue
        table = defaultdict(lambda: defaultdict(Form))

        def add(x, d, y, e, scale, h, g, common, k, r):
            # h is the common count in B. k is the count in the second
            # target for a same-source pair. r is the product of masses.
            left, right = label(x, d), label(y, e)

            def put(kind, j, t, weight, gram):
                if not weight:
                    return
                dic = table[kind, j, t]
                for i, row in enumerate(gram):
                    for l, f in enumerate(row):
                        dic[(left, i), (right, l)].add(f, scale * weight)

            def blocks(j, t, w):
                put("vector", j, t, w, g)
                if scalar:
                    put("mass", j, t, w, [[g[0][0], 10 * g[0][1]], [10 * g[1][0], 10 * r]])

            for j in levels:
                blocks(j, 0, kernel(j, b, d[0], e[0], h))
                if removed and h:
                    f = kernel(j, b - 1, d[0] - 1, e[0] - 1, h - 1)
                    if f:
                        put("endpoint", j, 0, f, [row[:2] for row in common[:2]])
                        put(
                            "residual",
                            j,
                            0,
                            f,
                            [[h * w - z for w, z in zip(row, q)] for row, q in zip(g, common)],
                        )
            if x == y:
                n = a if x else c
                for j, t in mixed:
                    w = kernel(j, b, d[0], e[0], h) * kernel(t, n, d[1], e[1], k)
                    blocks(j, t, w)

        for x in range(2):
            order = (c, b, a) if x else o
            v = s.views[order]
            for d in sorted({p.degree() for p in v.rows(0)}):
                add(
                    x,
                    d,
                    x,
                    d,
                    order[0],
                    d[0],
                    *_diagonal(s, order, d),
                    d[1],
                    root(s, order, d, "second"),
                )
            for y in range(x, 2):
                cross = int(x != y)
                source = (a, c, b) if cross else order
                for p in s.views[source].rows(cross):
                    d = p.degree()[::-1] if cross else p.degree()
                    e = p.degree(1)[::-1] if cross else p.degree(1)
                    scale = order[0] * (c if cross else order[0] - 1)
                    prod = pair(s, source, p, "product") if scalar else None
                    add(x, d, y, e, scale, *_entries(p), p.counts[2][2], prod)

        for key, dic in sorted(table.items()):
            # Mixed targets are on a single side. Their two sides are independent.
            groups = (0, 1) if key[2] else (None,)
            for side in groups:
                labels = sorted(
                    {z for keys in dic for z in keys if side is None or z[0][0] == side}
                )
                if not labels:
                    continue
                block = [[dic[min(i, j), max(i, j)] for j in labels] for i in labels]
                s.blocks.append(block)
                output[o, key, side] = labels, block
    if old != len(s.ids):
        raise ValueError("Install spectral moments first.")
    return output
