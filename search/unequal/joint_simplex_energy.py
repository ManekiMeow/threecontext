"""Couple the spread and ordinary simplex Grams by projecting P_B f_x.

Call after joint_simplex.apply(s) and joint_simplex_two.apply(s,blocks).
"""

from collections import defaultdict
from math import lcm

from unequal import Form, total


def exact(v, n):
    if any(c % n for c in v.values()):
        raise ArithmeticError("Unexpected normalization")
    return Form({i: c // n for i, c in v.items()})


def table(s, o, d, blocks, Ex):
    m = d[0]
    den = lcm(*range(1, m + 1))
    T, A, _ = s.incidence_parts[o, d]
    t, w, M = [exact(T[j][j], 10) for j in [0, 3, 1]]
    labels, paths = blocks[o, d, "paths"]
    if m > 1:
        spread, Y = blocks[o, d, "spread"]
    D = {}
    U = {}
    E = {}  # m times the energy

    def mark(g, kind):
        return s.var("simplex_energy", o, d, g, kind)

    E["x"] = m * Ex
    D["x"] = mark("x", "D") if m > 1 else w
    for side in [0, 1]:
        left = exact(T[3][5], 10) if side else exact(A[3][1], 10) - w
        groups = sorted((j, h) for j, h, i in labels[2:] if j == side and i)
        for g in groups:
            v = (*g, 1)
            i = labels.index(v)
            E[g] = paths[i][i]
            if m > 1:
                k = spread.index(v)
                E[g] = E[g] + exact(Y[k][k], den)
            if g == groups[-1]:
                U[g] = left
            else:
                U[g] = mark(g, "D" if g[1] == 1 else "U")
                left = left - U[g]
            D[g] = U[g] if g[1] == 1 else mark(g, "D")
        if not groups:
            s.eq.append(left)
    E["rest"] = m * M - total(E.values())
    D["rest"] = t - total(D.values())
    return t, w, E, D, U


def enlarge(M, x, r):
    return [[r] + x] + [[v] + row for v, row in zip(x, M, strict=True)]


def extend(s, o, d, blocks, extra, Ex):
    m = d[0]
    den = lcm(*range(1, m + 1))
    T, A, _ = s.incidence_parts[o, d]
    t, w, E, D, U = table(s, o, d, blocks, Ex)
    labels = list(D)
    # Diagonal energy table with one extra common column.
    M = [[E[g] if g == h else Form() for g in labels] for h in labels]
    out = {}
    out["weighted"] = (["edge"] + labels, enlarge(M, [m * D[g] for g in labels], m * w))

    if m > 1:
        labels, Y = blocks[o, d, "spread"]
        lead, P = blocks[o, d, "simplex"]
        J = den * (m * Ex - t)
        K = den * (m * D["x"] - w)

        def spread(v):
            if v == 2:
                return den * (m - 1) * t - K
            side, h, i = v
            if not i:
                return P[1][lead.index(v)]
            return den * (m * D[side, h] - U[side, h])

        B = enlarge(Y, [Form() for _ in labels], J)
        out["coupled"] = (
            ["H", "J"] + labels,
            enlarge(B, [K] + [spread(v) for v in labels], den * (m - 1) * w),
        )

    first, Q = blocks[o, d, "base"]

    def cross(v):
        if v == 0 or v == 2:
            return 10 * (t - w)
        if v == "T":
            return -10 * w
        if v == "AT":
            return A[3][2] - 10 * w
        if v == "ACS":
            return A[3][5]
        side, h, i = v
        return 10 * U[side, h] if i else 10 * Q[4][first.index(v)]

    for kind, diagonal in [("extended", T[3][3]), ("projected", A[3][3])]:
        labels, B = extra[o, d, kind]
        G = enlarge(B, [Form() for _ in labels], 10 * t)
        out[kind] = (
            ["PBx", "x"] + labels,
            enlarge(G, [10 * w] + [cross(v) for v in labels], diagonal),
        )
    labels, paths = blocks[o, d, "paths"]
    I = [i for i in range(2, len(labels)) if labels[i][0]]
    cols = [labels[i] for i in I]
    G = [[10 * paths[i][j] for j in I] for i in I]
    out["C"] = (["CPBx"] + cols, enlarge(G, [cross(v) for v in cols], T[7][7]))
    for _, B in out.values():
        s.blocks.append(B)
    return out, D


def projected(s, o, d, out):
    """Project the simplex H onto A and C, leaving only two new diagonal moments."""
    T, A, _ = s.incidence_parts[o, d]
    m = d[0]
    den = lcm(*range(1, m + 1))

    def scaled(v):
        return den * exact(v, 10)

    norm = [A[3][3], T[7][7]]
    if m == 1:
        return [exact(u, 10) for u in norm]
    labels, Q = out["coupled"]
    Z = [s.var("simplex_energy", o, d, j, "Z") for j in [0, 1]]
    s.pos.append(exact(T[3][3], 10) - Z[0] - Z[1])
    diagonal = [den * m * q - scaled(u) for q, u in zip(Z, norm, strict=True)]
    names = ["H", "J", 2, "A1", "C0", "C1"]
    sets = [[i] for i in range(3)]
    for j, k in [(0, 1), (1, 0), (1, 1)]:
        sets.append(
            [
                i
                for i in range(3, len(labels))
                if labels[i][0] == j and labels[i][2] == k
            ]
        )
    G = [[total(Q[i][j] for i in I for j in J) for J in sets] for I in sets]
    X = [
        diagonal[0],
        G[0][1],
        G[0][3],
        G[0][3],
        scaled(A[3][2] - T[0][0]),
        -1 * scaled(A[3][5]),
    ]
    Y = [diagonal[1], Form(), G[0][5], -1 * scaled(A[7][1]), G[0][4], G[0][5]]
    G = enlarge(G, X, diagonal[0])
    G = enlarge(G, [-1 * scaled(A[3][7])] + Y, diagonal[1])
    out["labels"] = (["CH", "AH"] + names, G)
    s.blocks.append(G)
    return Z


def global_bounds(s, o, Z):
    """Swap the endpoint in each weighted diagonal sum."""
    from joint_spectral import root

    a, b, c = o
    r = (b, a, c)
    orders = sorted({p.degree() for p in s.views[r].rows(0)})
    den = lcm(*(h[0] for h in orders))
    up = [Form(), Form(), Form()]
    low = [Form(), Form(), Form()]
    for h in orders:
        f = den // h[0]
        T = s.incidence_parts[r, h][0]
        for j in [0, 1]:
            up[j].add(root(s, r, h, "diag" if not j else "diag_mix"))
            low[j].add(exact(T[3 + j][3 + j], 10), f)
        up[2].add(root(s, r, h, "q"))
        low[2].add(exact(T[0][0], 10), f)
    for i in [0, 1]:
        up[2].add(up[i], -1)
        low[2].add(low[i], -1)
    for x, y, z in zip(Z, low, up, strict=True):
        s.pos.extend([a * den * x - b * y, 10 * b * z - 9 * a * x])


def edge_covariance(s, o, d, D, force_mass):
    """The centered edge scalars z, X and optionally t_b."""
    from joint_density import key
    from joint_spectral import root

    def r(name):
        return root(s, o, d, name)

    a, b, c = o
    m = d[0]
    v = s.views[o]
    mass = force_mass or ("rect_mix", o, d) in s.ids
    f, y, e, h = [Form() for _ in range(4)]
    for p in v.rows(1, d):
        if p.edges:
            k = key(v, p)
            f.add(s.var("wedge_fourth", k), b)
            y.add(s.var("path_edge", k), b)
            if mass:
                e.add(s.views[b, a, c].energy[p.renamed(True, False).counts], b)
                h.add(s.var("wedge_second", (b, a, c), p.degree(1), d), b)
    x = m * D - r("w")
    V = [[m * f - r("diag"), x], [x, m * y - r("second")]]
    labels = ["z", "X"]
    if mass:
        x = m * e - r("qm")
        y = m * s.var("rect_mix", o, d) - r("y")
        V = enlarge(V, [x, y], m * h - r("mass2"))
        labels = ["t"] + labels
    if m == 1:
        s.eq.extend(f for i, row in enumerate(V) for f in row[: i + 1])
    else:
        s.blocks.append(V)
    return labels, V


def apply(s, blocks, extra, *, projections=True, force_mass=False):
    """Add the weighted and coupled Grams, returning their labels and entries."""
    out = {}
    D0 = defaultdict(Form)
    for o, v in s.views.items():
        a, b, c = o
        Ex = defaultdict(Form)
        edge = s.views[b, a, c]
        for p in edge.rows(1):
            if p.edges:
                Ex[p.degree(1)].add(edge.energy[p.counts], b)
        totals = [Form(), Form()]
        Z = [Form(), Form(), Form()]
        for d in sorted({p.degree() for p in v.rows(0)}):
            matrices, D = extend(s, o, d, blocks, extra, Ex[d])
            matrices["edges"] = edge_covariance(s, o, d, D["x"], force_mass)
            if projections:
                x, y = projected(s, o, d, matrices)
                Z[0].add(x)
                Z[1].add(y)
                Z[2].add(exact(s.incidence_parts[o, d][0][3][3], 10) - x - y)
            for kind, block in matrices.items():
                out[o, d, kind] = block
            D0[o].add(D["x"], a)
            totals[0].add(D["x"], a)
            for g, r in D.items():
                if isinstance(g, tuple):
                    totals[g[0]].add(r, a)
        for h in sorted({p.degree() for p in edge.rows(0)}):
            T = s.incidence_parts[(b, a, c), h][0]
            for i in [0, 1]:
                totals[i].add(exact(T[3 + i][3 + i], 10), -b)
        s.eq.extend(totals)
        degrees = sorted({p.degree() for p in v.rows(0)})
        if all(("rect_mix", o, d) in s.ids for d in degrees):
            from joint_spectral import root

            opp = sorted({p.degree() for p in edge.rows(0)})
            s.eq.append(
                a * total(s.var("rect_mix", o, d) for d in degrees)
                - b * total(root(s, (b, a, c), h, "second") for h in opp)
            )
        if projections:
            global_bounds(s, o, Z)
    for (a, b, c), u in D0.items():
        if a < b:
            s.eq.append(u - D0[b, a, c])
    return out
