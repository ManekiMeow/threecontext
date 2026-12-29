"""Center each slot on a partner and project onto its actual line.

Use directly on the pair Grams, with no new variables.
See JOINT_REVIEW_BESSEL.md.
"""

from joint_spectral import degrees
from unequal import Form


def columns(p, i):
    def neighbors(h):
        return [r for r, (k, z) in enumerate(p.cells, 3) if k == h and z & (1 << i)]

    return [[0], [1 + i], neighbors(1), neighbors(2), p.proj(i, 1), p.proj(i, 2)]


def matrix(v, *, full=False):
    a, b, _ = v.context_sizes

    def label(d):
        return d if full else d[0]

    groups = sorted({label(d) for d in degrees(v)})
    n = 8 * len(groups)
    H = [[Form() for _ in range(n)] for _ in range(n)]
    phi = (2, 4, 2, None, 4, None)

    def add(d, e, h, G, m):
        r = 8 * groups.index(label(d))
        t = 8 * groups.index(label(e))
        if r > t:
            return
        x, y = d[0], e[0]
        for i in range(6):
            for j in range(6):
                H[r + i][t + j].add(G[i][j], m * (b * h - x * y))
            for j, z in enumerate((2, 4)):
                w = phi[i]
                if w is not None:
                    H[r + i][t + j + 6].add(G[w][z], m * b)
                    H[r + j + 6][t + i].add(G[z][w], m * b)
                H[r + i][t + j + 6].add(G[i][z], -m * x)
                H[r + j + 6][t + i].add(G[z][i], -m * y)
        for i, w in enumerate((2, 4)):
            for j, z in enumerate((2, 4)):
                H[r + i + 6][t + j + 6].add(G[w][z], m * (b - 1))

    for p in v.rows(0):
        d, e = p.degree(), p.degree(1)
        l, r = columns(p, 0), columns(p, 1)
        add(d, d, d[0], [[p.inner(x, y) for y in l] for x in l], a)
        add(d, e, p.counts[1][2], [[p.inner(x, y) for y in r] for x in l], a * (a - 1))
    for i in range(n):
        for j in range(i):
            H[i][j] = H[j][i]
    return groups, H


def apply(s, *, full=False):
    for o in sorted(s.views):
        _, M = matrix(s.views[o], full=full)
        s.blocks.append(M)
