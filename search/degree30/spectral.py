"""Global fourth-moment cuts for the two-root GHZ relaxation.

Valid for ten events per context in any dimension. The extra blocks have
integer entries linear in the existing moments, with no new variables.
"""

from collections import defaultdict
from model import Form, total


def _cap(d):
    """p_i <= 1/k times numerator. Return the numerator and denominator."""
    a, b = sorted(d)
    if a == 1:
        return 1, 25
    if a == 2:
        # Sector inequality, with both caps 2/9 or with one cap 2/9.
        return (5, 54) if b == 2 else (14, 135)
    return 1, 9


def apply(s, *, compact=True, dimension19=False):
    """Append one 3-by-3 arrowhead per unordered degree type."""
    rows = defaultdict(list)
    for p in s.pairs.values():
        rows[p.colours[1], p.degree()].append(p)
    for dest, d in sorted(rows):
        if dest or d[0] > d[1]:
            continue
        same = rows[0, d]
        t = total(p.g[1][1] for p in same)
        q = [total(p.inner([1], p.proj(0, b)) for p in same) for b in (1, 2)]
        u, v = q
        zero = Form()
        h = [[t, u, v], [u, u, zero], [v, zero, v]]
        k = [[u + v, u, v], [u, u, zero], [v, zero, v]]
        # 10 E[p_i^2] <= cap * 10 E[p_i].
        num, den = _cap(d)
        bound, factor = (41, 20) if dimension19 else (21, 10)
        limit = (3 * factor - bound) * num * t
        scale = factor * den
        top = [
            [(bound * den) * h[i][j] + limit - scale * k[i][j] for j in range(3)] for i in range(3)
        ]

        cols = {}

        def add(key, vec, mass, mult):
            col, norm = cols.setdefault(key, ([Form() for _ in range(3)], Form()))
            for i, x in enumerate(vec):
                col[i].add(x, mult)
            norm.add(mass, mult)

        add("root", [t, u, v], t, 1)
        for p in same:
            a = tuple(p.counts[j][2] for j in (1, 2))
            if a == (0, 0):
                continue
            key = (0, a) if compact else (0, a, p.degree(1))
            col = [zero] + [p.inner([2], p.proj(0, j)) for j in (1, 2)]
            add(key, col, p.g[2][2], 9)
        for j, degree in ((1, d), (2, d[::-1])):
            for p in rows[1, degree]:
                a = p.counts[2][2]
                if not a:
                    continue
                key = (j, a) if compact else (j, a, p.degree(1))
                col = [zero] * 3
                col[3 - j] = p.inner([2], p.proj(0, 2))
                add(key, col, p.g[2][2], 10)
        values = list(cols.values())
        block = [row + [scale * col[i] for col, _ in values] for i, row in enumerate(top)]
        for i, (col, norm) in enumerate(values):
            block.append(
                [scale * x for x in col]
                + [scale * norm if i == j else zero for j in range(len(values))]
            )
        s.blocks.append(block)
