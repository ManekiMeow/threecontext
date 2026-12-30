"""Capacity of a pair shared by sixes into the eleven. See SIX_PROFILES.md."""

from unequal import Form


def rows(s):
    """In order (T,A,B), fix y in T and charge each six x in A seeing y."""
    v = s.views[10, 10, 11]
    blocks = {}

    def add(p, z, factor, n=1):
        d = p.degree()
        slots = [[0], [1], p.neighbours(1), p.neighbours(2), p.proj(0, 2), [z]]
        if d not in blocks:
            blocks[d] = [[Form() for _ in slots] for _ in slots]
        b = blocks[d]
        for j, L in enumerate(slots):
            for k in range(j, 6):
                b[j][k].add(p.inner(L, slots[k]), factor * (1 if k == 5 else n))

    for p in v.rows(1):
        k, degree = p.degree(1)
        if p.edges and degree == 6:
            if k not in (3, 4):
                raise ValueError(
                    "Requires the classification of sixes toward the eleven"
                )
            add(p, p.cell(0, 2), -100, k - 1)
    for p in v.rows(0):
        m = p.counts[1][2]
        u = sum(p.counts[2])
        if m and u in (4, 5) and p.degree() in blocks:
            add(p, 2, 90 * min(m, 6 - u))

    for d, b in sorted(blocks.items()):
        for j in range(len(b)):
            for k in range(j):
                b[j][k] = b[k][j]
        yield d, b


def apply(s):
    for (r, t), b in rows(s):
        s.blocks.append(b)
        q, y, a, c, _, z = (row[i] for i, row in enumerate(b))
        s.pos.extend(
            [
                q - 9 * y,
                q - 9 * z,
                9 * (y + z) - q,
                r * q - 9 * a,
                (1 - r) * q + 9 * a,
                t * q - 9 * c,
                (2 - t) * q + 9 * c,
            ]
        )
