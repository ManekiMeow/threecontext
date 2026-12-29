"""Private-list threshold and coverage Grams. See JOINT_TRIPLES_THRESHOLD.md."""

from unequal import Form


def matrix(n):
    return [[Form() for _ in range(n)] for _ in range(n)]


def rows(s, o):
    """Use maximality and triangle freedom. Yield degree, test, threshold and block."""
    a, b, c = o
    for d in sorted({p.degree() for p in s.views[o].rows(0)}):
        total = matrix(7)
        edges = matrix(6)
        cuts = {k: matrix(7) for k in range(2, d[0])}
        for p in s.views[o].rows(0, d):
            r, u = p.counts[1][0], p.counts[2][1]
            if not u:
                continue
            cols = [[0], [1], p.neighbours(1), p.neighbours(2), p.proj(0, 1), [2], [p.cell(2, 2)]]
            for j, left in enumerate(cols):
                for i in range(j, 7):
                    mark = p.inner(left, cols[i])
                    factor = -a * (a - 1) * (1 if i == 6 else u)
                    total[j][i].add(mark, factor)
                    if i < 6:
                        edges[j][i].add(mark, -a * (a - 1) * max(r, u))
                    for k, cut in cuts.items():
                        if r <= k:
                            cut[j][i].add(mark, factor)

        for p in s.views[a, c, b].rows(1, d[::-1]):
            n, t = p.counts[0][1], p.counts[2][2]
            if p.edges or not n:
                continue
            cols = [[0], [1], p.neighbours(2), p.neighbours(1), p.proj(0, 2), [p.cell(0, 2)], [2]]
            for j, left in enumerate(cols):
                for i in range(j, 7):
                    mark = p.inner(left, cols[i])
                    factor = a * c * (1 if 5 in (j, i) else n)
                    total[j][i].add(mark, factor)
                    if i < 6:
                        edges[j][i].add(mark, factor * t)
                    for k, cut in cuts.items():
                        if t <= k:
                            cut[j][i].add(mark, factor)

        blocks = {("total", 0): total, ("edges", 0): edges}
        blocks.update({("cut", k): cut for k, cut in cuts.items()})
        for (kind, k), block in blocks.items():
            for j in range(len(block)):
                for i in range(j):
                    block[j][i] = block[i][j]
            yield (d, kind, k), block


def deficits(o, key, block):
    """Parts independent of t and r. The coverage test also drops v."""
    a, b, c = o
    (d, e), _, _ = key
    q, x, nb, nc, _, y, *tail = [row[j] for j, row in enumerate(block)]
    yield q - 9 * x
    yield q - 9 * y
    yield (a - 11) * q + 9 * (x + y)
    yield d * q - 9 * nb
    yield (b - 9 - d) * q + 9 * nb
    yield e * q - 9 * nc
    if tail:
        yield q - 9 * tail[0]
        yield (c - 10 - e) * q + 9 * (tail[0] + nc)
    else:
        yield (c - 9 - e) * q + 9 * nc


def apply(s, *, edges=True):
    """Complement the singleton test in joint_triples_private without new coordinates."""
    for o in sorted(s.views):
        for key, block in rows(s, o):
            if key[1] == "total":
                for i, j in [(0, 2), (0, 3), (4, 4), (2, 5), (3, 5), (4, 5)]:
                    s.eq.append(block[i][j])
            elif key[1] == "cut" or edges:
                s.blocks.append(block)
                s.pos.extend(deficits(o, key, block))
