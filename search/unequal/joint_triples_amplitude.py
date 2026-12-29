"""Center the third-context lists while retaining transfer amplitudes."""

from unequal import Form


def matrix(s, o):
    """A,B,C ordered. The center i lies in B, and y,z lie in A."""
    a, b, c = o
    v = s.views[o]
    edges = [p for p in v.rows(1) if p.edges]
    labels = sorted({p.degree() for p in edges})
    centers = sorted({p.degree(1) for p in edges})
    low = min(h[1] for h in centers)
    size = c - low
    tags = [h for h in centers if h[1] > low]
    n = len(labels)
    m = 2 * n + len(tags)
    out = [[Form() for _ in range(m)] for _ in range(m)]

    def put(d, h, factor, t, x, y, w):
        i, j = labels.index(d), labels.index(h)
        out[i][j].add(t, factor)
        out[n + i][j].add(x, factor)
        out[i][n + j].add(y, factor)
        out[n + i][n + j].add(w, factor)

    for p in edges:
        d, h = p.degree(), p.degree(1)
        e = d[1]
        t, x = p.g[2][2], p.g[1][2]
        put(d, d, a * b * e * (size - e), t, x, x, v.energy[p.counts])
        if h in tags:
            k = 2 * n + tags.index(h)
            for i, val in ((labels.index(d), t), (n + labels.index(d), x)):
                out[i][k].add(val, a * b * e * (h[1] - low))
                out[k][i] = out[i][k]

    for p in v.rows(0):
        m, r = p.counts[1][2], p.counts[2][2]
        if not m:
            continue
        d, h = p.degree(), p.degree(1)
        k = p.cell(1, 3)
        i, j = (p.projections[u, 1, 3] for u in (0, 1))
        put(
            d,
            h,
            a * (a - 1) * (size * r - d[1] * h[1]),
            p.g[k][k],
            p.g[1][k],
            p.g[2][k],
            p.g[i][j],
        )

    for p in s.views[b, a, c].rows(0):
        h = p.degree()
        if h in tags:
            k = 2 * n + tags.index(h)
            out[k][k].add(p.g[1][1], b * (h[1] - low) * (c - h[1]))

    for i, row in enumerate(out):
        for j in range(i):
            row[j] = out[j][i]
    return labels, tags, low, out


def apply(s):
    for o in sorted(s.views):
        s.blocks.append(matrix(s, o)[-1])
