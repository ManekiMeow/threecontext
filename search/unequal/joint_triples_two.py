"""Inject two-neighbor centers into pairs with exactly the complementary union."""

from unequal import Form


def rows(s, o):
    """In order C,A,B match a center x in A with N_C(x)={y,z}."""
    c, a, b = o
    v = s.views[o]
    blocks = {}

    def add(key, p, last, partner, factor):
        cols = [
            [(1, i) for i in indices]
            for indices in ([0], [1], p.neighbours(1), p.neighbours(2), p.proj(0, 2))
        ] + [last, [(1, partner)]]
        if key not in blocks:
            blocks[key] = [[Form() for _ in cols] for _ in cols]
        block = blocks[key]
        for j, left in enumerate(cols):
            for k in range(j, len(cols)):
                for u, i in left:
                    for t, h in cols[k]:
                        block[j][k].add(p.g[i][h], factor * u * t)

    for p in v.rows(1):
        if not p.edges or p.degree(1)[0] != 2:
            continue
        union = b - p.degree(1)[1]
        # Single remaining C partner. The B union is the complement of the x list.
        last = [(1, 0)] + [
            (-1, j) for j, (side, mask) in enumerate(p.cells, 3) if side == 2 and mask & 2
        ]
        add((p.degree(), union), p, last, p.cell(0, 2), -c * a)

    for p in v.rows(0):
        key = p.degree(), sum(p.counts[2])
        if not p.counts[1][2] or key not in blocks:
            continue
        last = [(1, j) for j, (side, _) in enumerate(p.cells, 3) if side == 2]
        add(key, p, last, 2, c * (c - 1))

    for key, block in sorted(blocks.items()):
        for j in range(len(block)):
            for k in range(j):
                block[j][k] = block[k][j]
        yield key, block


def deficits(o, key, block):
    """The 1−9p deficits of disjoint parts of C, A, B summed over unmatched pairs."""
    c, a, b = o
    (r, t), union = key
    q, y, na, nb, _, cover, z = [row[j] for j, row in enumerate(block)]
    yield q - 9 * y
    yield q - 9 * z
    yield (c - 11) * q + 9 * (y + z)
    yield r * q - 9 * na
    yield (a - r - 9) * q + 9 * na
    yield t * q - 9 * nb
    yield (union - t) * q - 9 * (cover - nb)
    yield (b - union - 9) * q + 9 * cover


def apply(s):
    """Requires maximal triangle freedom and distinct C-lists of members of A."""
    for o in sorted(s.views):
        for key, block in rows(s, o):
            s.blocks.append(block)
            s.pos.extend(deficits(o, key, block))
