"""Private-list consistency on triples in a maximal triangle-free extension."""

from collections import defaultdict

from unequal import Form


def matrix():
    return [[Form() for _ in range(9)] for _ in range(9)]


def rows(s, o):
    """Match x,y in A and v in C. The varying column is v or y respectively."""
    a, b, c = o
    blocks = defaultdict(matrix)
    used = set()

    def add(key, p, cols, varying, length, factor):
        block = blocks[key]
        for j, left in enumerate(cols):
            for k in range(j, len(cols)):
                n = 1 if varying in (j, k) else length
                block[j][k].add(p.inner(left, cols[k]), n * factor)

    for p in s.views[o].rows(0):
        r, u = p.counts[1][0], p.counts[2][1]
        if not u or min(r, u) != 1:
            continue
        key = p.degree(), r
        used.add(key)
        cols = [
            [0],
            [1],
            p.neighbours(1),
            p.neighbours(2),
            p.proj(0, 1),
            [2],
            [p.cell(2, 2)],
            [p.cell(1, 1)],
            [p.projections[0, 1, 1]],
        ]
        add(key, p, cols, 6, u, -a * (a - 1))

    for p in s.views[a, c, b].rows(1):
        key = p.degree()[::-1], p.counts[2][2]
        n = p.counts[0][1]
        if p.edges or not n or key not in used:
            continue
        cols = [
            [0],
            [1],
            p.neighbours(2),
            p.neighbours(1),
            p.proj(0, 2),
            [p.cell(0, 2)],
            [2],
            [p.cell(2, 3)],
            [p.projections[0, 2, 3]],
        ]
        add(key, p, cols, 5, n, a * c)

    for key, block in sorted(blocks.items()):
        for j in range(len(block)):
            for k in range(j):
                block[j][k] = block[k][j]
        yield key, block


def deficits(o, key, block):
    """Sum 10−90p on each part of the three contexts separately."""
    a, b, c = o
    (d, e), r = key
    q, x, nb, nc, _, y, v, t, _ = [row[j] for j, row in enumerate(block)]
    yield q - 9 * x
    yield q - 9 * y
    yield (a - 11) * q + 9 * (x + y)
    yield r * q - 9 * t
    yield (d - r) * q - 9 * (nb - t)
    yield (b - 9 - d) * q + 9 * nb
    yield q - 9 * v
    yield e * q - 9 * nc
    yield (c - 10 - e) * q + 9 * (v + nc)


def apply(s):
    """Use only with maximality. No new coordinates."""
    for o in sorted(s.views):
        for key, block in rows(s, o):
            s.blocks.append(block)
            s.pos.extend(deficits(o, key, block))
