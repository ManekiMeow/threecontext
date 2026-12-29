"""Common-neighbor capacity with the other endpoint amplitude. No new coordinates."""

from collections import defaultdict
from unequal import Form, total


def capacities(s, o):
    """y,z in A have a common neighbor i in B. Compare d_C(i) with U(y,z)."""
    a, b, c = o
    v = s.views[o]

    # Fields store sum of 1, t_i, t_y, x_iy, x_iz, |u_y|², (u_y,u_z), |u_z|².
    def empty():
        return [Form() for _ in range(8)]

    def add(data, cols, fac):
        for row, val in zip(data, cols, strict=True):
            row.add(val, fac)

    # For d_A=2 (two A neighbors of i), the last norm |u_z|² is known per y.
    small = defaultdict(empty)
    degree = defaultdict(empty)
    cap = defaultdict(empty)
    for p in v.rows(1):
        if not p.edges:
            continue
        d, k = p.degree(1)
        if d < 2:
            continue
        q = d - 1
        x = p.g[1][2]
        t = p.g[2][2]
        w = v.energy[p.counts]
        vals = (
            q * p.r,
            q * t,
            q * p.g[1][1],
            q * x,
            t - x,
            q * w,
            x - w,
            t - 2 * x + w if d == 2 else Form(),
        )
        h = p.degree()
        add(degree[k, h], vals, b)
        if d == 2:
            add(small[k, h], vals, b)
    for p in v.rows(0):
        m = p.counts[1][2]
        if not m:
            continue
        j = p.cell(1, 3)
        y = p.projections[0, 1, 3]
        z = p.projections[1, 1, 3]
        h = p.degree()
        k = c - sum(p.counts[2])
        vals = (
            m * p.r,
            p.g[j][j],
            m * p.g[1][1],
            p.g[1][j],
            p.g[2][j],
            p.g[y][y],
            p.g[y][z],
            p.g[z][z],
        )
        add(cap[k, h], vals, a - 1)
    return degree, cap, small


def block(s, rows):
    """The last amplitude uses a single column shared by all y degree classes."""
    mat = [[Form() for _ in range(2 * len(rows) + 1)] for _ in range(2 * len(rows) + 1)]
    for j, (r, t, f, x, y, w, z) in enumerate(rows):
        i = 2 * j
        mat[i][i] = t
        mat[i][i + 1] = mat[i + 1][i] = x
        mat[i + 1][i + 1] = w
        mat[i][-1] = mat[-1][i] = y
        mat[i + 1][-1] = mat[-1][i + 1] = z
        mat[-1][-1].add(w)
        s.pos.extend([r, 10 * r - 9 * t, 10 * r - 9 * f, f - w])
    if rows:
        s.blocks.append(mat)


def apply(s, *, maximal=True):
    """Set maximal=False on controls without maximality or without two-neighbor lists."""
    start = len(s.ids)
    for o in s.views:
        degree, cap, small = capacities(s, o)
        if not degree:
            continue
        for k in sorted({k for k, h in cap}):
            if k >= max(r for r, h in degree):
                continue
            rows = []
            for h in sorted({h for r, h in degree if r <= k} | {h for r, h in cap if r <= k}):

                def diff(i):
                    return total(
                        row[i] for (r, d), row in degree.items() if d == h and r <= k
                    ) - total(row[i] for (r, d), row in cap.items() if d == h and r <= k)

                rows.append([diff(i) for i in range(7)])
            block(s, rows)
        if maximal:
            for k in sorted({k for k, h in small}):
                hs = sorted({h for r, h in set(small) | set(cap) if r == k})
                rows = [[x - y for x, y in zip(cap[k, h], small[k, h], strict=True)] for h in hs]
                for r, t, f, x, y, w, z, u in rows:
                    s.blocks.append([[t, x, y], [x, w, z], [y, z, u]])
                    s.pos.extend([r, 10 * r - 9 * t, 10 * r - 9 * f, f - w])
    if start != len(s.ids):
        raise ValueError("Missing prior coordinates")
