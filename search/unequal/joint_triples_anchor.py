"""Singleton labels at the target of incidence covariances. See JOINT_TRIPLES_ANCHOR.md."""

from unequal import Form, total


def triple(source):
    return (source, *sorted({0, 1, 2} - {source}))


def matrix(s, target, limit=5):
    """Use physical labels 0,1,2. A threshold of None keeps both degrees exactly."""
    shape = s.context_sizes
    n = shape[target]

    def group(d):
        return d if limit is None else int(max(d) >= limit)

    labels = sorted(
        (x, h, j)
        for x in range(3)
        for h in {group(p.degree()) for p in s.views[tuple(shape[k] for k in triple(x))].rows(0)}
        for j in range(4)
    )
    loc = {key: j for j, key in enumerate(labels)}
    out = [[Form() for _ in labels] for _ in labels]

    def add(left, right, factor, p):
        if not factor:
            return
        x, h, L, _ = left
        y, w, R, _ = right
        for i, col in enumerate(L):
            a = loc[x, h, i]
            for j, row in enumerate(R):
                b = loc[y, w, j]
                if a <= b:
                    out[a][b].add(p.inner(col, row), factor)

    def desc(p, index, order):
        x = order[p.colours[index]]
        sides = triple(x)[1:]
        colours = tuple(order.index(z) for z in sides)
        d = p.degree(index)
        if colours[0] > colours[1]:
            d = d[::-1]
        cols = [[0], [index + 1]]
        for k in colours:
            cells = [j for j, (u, z) in enumerate(p.cells, 3) if u == k and z & (1 << index)]
            if p.edges and p.colours[1 - index] == k:
                cells.append(2 - index)
            cols.append(cells)
        size = 1 if x == target else d[sides.index(target)]
        return x, group(d), cols, size

    for x, a in enumerate(shape):
        for y in range(x, 3):
            order = triple(x) if x == y else (x, y, 3 - x - y)
            o = tuple(shape[k] for k in order)
            for p in s.views[o].rows(int(x != y)):
                left, right = desc(p, 0, order), desc(p, 1, order)
                k, l = left[-1], right[-1]
                m = int(bool(p.edges)) if target in (x, y) else p.counts[order.index(target)][2]
                add(left, right, a * (shape[y] - int(x == y)) * (n * m - k * l), p)
                if x == y:
                    add(left, left, a * k * (n - k), p)
    for i in range(len(out)):
        for j in range(i):
            out[i][j] = out[j][i]
    return labels, out


def reduce(target, labels, block):
    """Drop the three columns determined by sums from the two other sources."""
    eq = []
    omit = set()
    for mark, x in enumerate(triple(target)):
        j = mark + int(mark != 0)
        left = [k for k, (y, h, z) in enumerate(labels) if (y, z) == (target, j)]
        right = [k for k, (y, h, z) in enumerate(labels) if (y, z) == (x, 1)] if mark else []
        omit.add(left[-1])
        for row in block:
            eq.append(total(row[k] for k in left) - total(row[k] for k in right))
    kept = [i for i in range(len(labels)) if i not in omit]
    return eq, [[block[i][j] for j in kept] for i in kept]


def apply(s, limit=5):
    for target, n in enumerate(s.context_sizes):
        if target != s.context_sizes.index(n):
            continue
        equations, block = reduce(target, *matrix(s, target, limit))
        s.eq.extend(row for row in equations if any(row.values()))
        s.blocks.append(block)
