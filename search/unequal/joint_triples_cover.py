"""Inject companions of a neighbour that misses four events. See JOINT_TRIPLES_COVER.md."""

from unequal import Form


def rows(s, o, *, partner=False, triples=True, companion=False):
    """The first root y is in C, its partner is z in C or x in A.

    For key (d, 0) take all eligible z, and for (d, 3) only d_B(z)=3.
    With partner=True the first test also retains f_z as a seventh column.
    """
    c, a, b = o
    if companion and (o != (10, 11, 10) or not partner or triples):
        raise ValueError("The exact companion test requires two tens around the eleven")
    v = s.views[o]
    blocks = {}

    def add(key, p, last, factor, z=None, count=1):
        # Each column is a signed sum of available vector labels.
        cols = [[(1, i) for i in indices] for indices in (
            [0], [1], p.neighbours(1), p.neighbours(2), p.proj(0, 2)
        )] + [last]
        if z is not None:
            cols.append([(1, z)])
        if key not in blocks:
            blocks[key] = [[Form() for _ in cols] for _ in cols]
        block = blocks[key]
        for j, left in enumerate(cols):
            for k in range(j, len(cols)):
                # For a (y,x) pair, sums of f_z occur once, including on the
                # diagonal by mutual orthogonality. Other entries occur count times.
                w = factor * (1 if k == 6 else count)
                for u, i in left:
                    for t, h in cols[k]:
                        block[j][k].add(p.g[i][h], w * u * t)

    for p in v.rows(1):
        if not p.edges:
            continue
        k, size = p.degree(1)
        if size != b - 4 or k < 2:
            continue
        d = p.degree()
        if companion and (k != 3 or d != (4, 3)):
            raise ValueError("The companion profiles are required")
        if d[1] not in (3, 4):
            raise ValueError("Four-cover test needs minimum C-to-B degree three and no triangles")
        # The second root x is in A. Take psi minus its B-neighbour sum.
        last = [(1, 0)] + [(-1, j) for j, (side, mask) in enumerate(p.cells, 3)
                          if side == 2 and mask & 2]
        add((d, 0), p, last, -c * a, p.cell(0, 2) if partner else None, k - 1)
        if triples and d[1] == 3 and k >= 3:
            add((d, 3), p, last, -c * a, count=k - 2)

    for p in v.rows(0):
        d = p.degree()
        if not p.counts[1][2] or sum(p.counts[2]) != 4 or (d, 0) not in blocks:
            continue
        if companion and p.counts[1:] != ((2, 2, 2), (1, 1, 2)):
            continue
        # The second root z is in C. Take all occupied B-cells.
        last = [(1, j) for j, (side, _) in enumerate(p.cells, 3) if side == 2]
        add((d, 0), p, last, c * (c - 1), 2 if partner else None)
        if (d, 3) in blocks and p.degree(1)[1] == 3:
            add((d, 3), p, last, c * (c - 1))

    for key, block in sorted(blocks.items()):
        for j in range(len(block)):
            for k in range(j):
                block[j][k] = block[k][j]
        yield key, block


def deficits(o, key, block):
    """The 1−9p deficits of disjoint parts of C, A, B summed over unmatched pairs."""
    c, a, b = o
    (r, t), _ = key
    q, y, na, nb, _, cover, *extra = [row[j] for j, row in enumerate(block)]
    yield q - 9 * y
    if extra:
        z, = extra
        yield q - 9 * z
        yield (c - 11) * q + 9 * (y + z)
    else:
        yield (c - 10) * q + 9 * y
    yield r * q - 9 * na
    yield (a - r - 9) * q + 9 * na
    yield t * q - 9 * nb
    yield (4 - t) * q - 9 * (cover - nb)
    yield (b - 4 - 9) * q + 9 * cover


def apply(s, *, partner=False, triples=True):
    """Requires distinct B lists in each of C and A, and C-to-B degree >=3, in every order."""
    for o in sorted(s.views):
        for key, block in rows(s, o, partner=partner, triples=triples):
            s.blocks.append(block)
            s.pos.extend(deficits(o, key, block))
