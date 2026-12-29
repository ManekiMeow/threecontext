"""Count common witnesses of a missing edge. See JOINT_TRIPLES_WITNESS.md."""

from unequal import Form


def matrix():
    return [[Form() for _ in range(8)] for _ in range(8)]


def rows(s, o):
    """The i and v slots vary over a Cartesian product in the first sum."""
    a, b, c = o
    for d in sorted({p.degree() for p in s.views[o].rows(0)}):
        marked, one, all_y = matrix(), matrix(), matrix()
        for p in s.views[o].rows(0, d):
            m, u = p.counts[1][2], p.counts[2][1]
            if not m or not u:
                continue
            cols = [
                [0],
                [1],
                p.neighbours(1),
                p.neighbours(2),
                p.proj(0, 1),
                [p.cell(1, 3)],
                [p.cell(2, 2)],
                [p.projections[0, 1, 3]],
            ]
            for j, left in enumerate(cols):
                for k in range(j, 8):
                    n_i = 1 if 5 in (j, k) or 7 in (j, k) else m
                    n_v = 1 if 6 in (j, k) else u
                    marked[j][k].add(p.inner(left, cols[k]), a * (a - 1) * n_i * n_v)

        for p in s.views[a, c, b].rows(1, d[::-1]):
            m = p.counts[2][0]
            if p.edges or not m:
                continue
            cols = [
                [0],
                [1],
                p.neighbours(2),
                p.neighbours(1),
                p.proj(0, 2),
                [p.cell(2, 1)],
                [2],
                [p.projections[0, 2, 1]],
            ]
            for j, left in enumerate(cols):
                for k in range(j, 8):
                    n_i = 1 if 5 in (j, k) or 7 in (j, k) else m
                    mark = p.inner(left, cols[k])
                    one[j][k].add(mark, a * c * n_i)
                    all_y[j][k].add(mark, a * c * n_i * p.degree(1)[0])

        for tag, l, h in (("lower", one, marked), ("upper", marked, all_y)):
            block = matrix()
            for j in range(8):
                for k in range(j, 8):
                    block[j][k] = block[k][j] = h[j][k] - l[j][k]
            yield (d, tag), block


def deficits(o, key, block):
    a, b, c = o
    (d, e), _ = key
    q, x, nb, nc, _, i, v, _ = [row[j] for j, row in enumerate(block)]
    yield q - 9 * x
    yield (a - 10) * q + 9 * x
    yield q - 9 * i
    yield (d - 1) * q - 9 * (nb - i)
    yield (b - 9 - d) * q + 9 * nb
    yield e * q - 9 * nc
    yield q - 9 * v
    yield (c - 10 - e) * q + 9 * (v + nc)


def apply(s):
    """Requires maximal triangle freedom. Adds no coordinates."""
    for o in sorted(s.views):
        for key, block in rows(s, o):
            s.blocks.append(block)
            s.pos.extend(deficits(o, key, block))
