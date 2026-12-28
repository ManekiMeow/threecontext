"""Covariances of degrees, probabilities and real overlaps on reverse rectangles."""

from collections import defaultdict

from joint_density import key
from joint_rectangles import _labels, _orders, _reverse
from joint_spectral import root
from unequal import Form, total


def _second(s, o, d):
    """Sum over i in A and z in B adjacent to i, with degree pair d at i."""
    a, b, c = o
    v = s.views[o]
    mass, overlap = Form(), Form()
    for p in v.rows(1, d):
        if p.edges:
            mass.add(s.var("wedge_second", (b, a, c), p.degree(1), d), a * b)
            overlap.add(s.var("path_edge", key(v, p)), a * b)
    return mass, overlap


def _degree_gram(s, o, cross, d, joint):
    """Raw basis 1, t_i, t_z, t_w, x_iz, x_iw, with degree d fixed at i."""
    a, b, c = o
    other = (a, c, b) if cross else o
    e = d[::-1] if cross else d
    r, t, h, m, y = [a * root(s, o, d, name) for name in ("r", "t", "second", "m", "y")]
    n, u = [a * root(s, other, e, name) for name in ("m", "y")]
    g = a * root(s, o, d, "mass_mix" if cross else "mass2")
    zz, xx = _second(s, o, d)
    ww, yy = _second(s, other, e)
    j = a * s.var("rect_mix", o, d) if joint else Form()
    k = a * s.var("rect_mix", other, e) if joint else Form()
    hit = int(not cross)
    l, f = d[cross] - hit, d[0] - hit
    choices = d[0] * l
    rows = [
        [choices * r, choices * t, l * m, f * n, l * t, f * t],
        [choices * h, l * y, f * u, l * h, f * h],
        [l * zz, g - hit * zz, l * j, y - hit * j],
        [f * ww, u - hit * k, f * k],
        [l * xx, h - hit * xx],
        [f * yy],
    ]
    return [[rows[min(i, j)][abs(i - j)] for j in range(6)] for i in range(6)]


def _marked(s, o, cross):
    """Cross moments of the raw basis and the six or three terminal counts."""
    a, b, c = o
    marks = defaultdict(lambda: [Form() for _ in range(6)])
    for other, mask in _labels(cross):
        v = s.views[a, c, b] if other else s.views[o]
        x, y = 1 + other, 1 + other + cross
        fac = a * (c if other else a - 1)
        u, t = (3 if mask & 1 else 1), (3 if mask & 2 else 1)
        hit = int(x == y and u == t)
        for p in v.rows(other):
            m, n = p.counts[x][u - 1], p.counts[y][t - 1]
            if not m or n <= hit:
                continue
            d = p.degree()[::-1] if other else p.degree()
            z, w = p.cell(x, u), p.cell(y, t)
            g = p.g
            vals = p.r, g[1][1], g[z][z], g[w][w], g[1][z], g[1][w]
            r = m * (n - hit)
            factors = r, r, n - hit, m - hit, n - hit, m - hit
            for row, form, mult in zip(marks[d, (other, mask)], vals, factors, strict=True):
                row.add(form, fac * mult)
    return marks


def _project(matrix, directions):
    """Integer congruence by sparse columns, used for endpoint exchange."""
    out = [[Form()] * len(directions) for _ in directions]
    for i, v in enumerate(directions):
        for j in range(i, len(directions)):
            w = directions[j]
            out[j][i] = out[i][j] = total((a * b) * matrix[u][t] for u, a in v for t, b in w)
    return out


def _panel(s, o, cross, mode):
    _, b, c = o
    active = {"mass": (0, 1, 2, 3), "overlap": (0, 1, 4, 5), "joint": tuple(range(6))}[mode]
    k = len(active)
    labels = _labels(cross)
    degrees = sorted({p.degree() for p in s.views[o].rows(0) if cross or p.degree()[0] > 1})
    n = k * len(degrees)
    size = n + len(labels)
    mat = [[Form() for _ in range(size)] for _ in range(size)]
    marks = _marked(s, o, cross)
    for h, d in enumerate(degrees):
        block = _degree_gram(s, o, cross, d, mode == "joint")
        for j, u in enumerate(active):
            row = mat[k * h + j]
            for i, v in enumerate(active):
                row[k * h + i] = block[u][v]
            for i, name in enumerate(labels):
                row[n + i] = marks[d, name][u]
    fac = b * (c if cross else b - 1)
    for _, v, counts in _reverse(s, o, cross, "count"):
        for j, name in enumerate(labels):
            for i in range(j, len(labels)):
                factor = counts[name] * counts[labels[i]]
                if factor:
                    mat[n + j][n + i].add(v, fac * factor)
    for i in range(size):
        for j in range(i):
            mat[i][j] = mat[j][i]
    if cross:
        s.blocks.append(mat)
        return
    # In the same context exchanging z,w fixes d, and swaps the private counts.
    even, odd = [], []

    def pair(j):
        even.append(((j, 1), (j + 1, 1)))
        odd.append(((j, 1), (j + 1, -1)))

    for j in range(0, n, k):
        even.extend((((j, 1),), ((j + 1, 1),)))
        for t in range(j + 2, j + k, 2):
            pair(t)
    for j in range(n, size, 3):
        pair(j)
        even.append(((j + 2, 1),))
    for basis in (even, odd):
        s.blocks.append(_project(mat, basis))


def apply(s, mode="mass", *, same_only=False):
    """Use after joint.extend. Only joint mode adds coordinates."""
    if mode not in ("mass", "overlap", "joint"):
        raise ValueError(mode)
    old = set(s.ids)
    for o, cross in _orders(s):
        if cross and (same_only or o[1] > o[2]):
            continue
        _panel(s, o, cross, mode)
    if any(key[0] != "rect_mix" for key in s.ids.keys() - old):
        raise ValueError("Missing spectral, edge or wedge coordinates. Use after joint.extend.")
