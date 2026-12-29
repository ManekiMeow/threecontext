"""Incidence sums with three named contexts. See JOINT_INCIDENCE.md.

Use after unequal.build(..., twice=True, star=True) and the density and
spectral families. All rooted Grams here have scale 100, including sums
over the partners. A single edge-profile Gram has scale 100 on a pair
average. Keep these scales independent of the context sizes.
"""

from joint_density import cap, product, square
from joint_spectral import pair, root, word
from unequal import Form, total


def matrix(n, f):
    return [[f(i, j) for j in range(n)] for i in range(n)]


def quad(g, x):
    return total(a * b * g[i][j] for i, a in enumerate(x) for j, b in enumerate(x))


def other(o, d):
    a, b, c = o
    return (a, c, b), d[::-1]


def adjacent(s, o, d):
    """Moments of 1, t, M, M', q, q' by ordered degree."""
    _, b, c = o

    def col(*key):
        return tuple(
            root(s, *key, h)
            for h in ("m", "y", "mass2", "q", "w", "qm", "qm_other", "diag")
        )

    r, t, H, mn, F = (
        root(s, o, d, h) for h in ("r", "t", "second", "mass_mix", "diag_mix")
    )
    m, y, mm, q, w, qm, qn, G = col(o, d)
    n, z, nn, u, v, un, um, J = col(*other(o, d))
    if (o, d) <= other(o, d):
        s.blocks.append(
            [
                [r, t, m, n, q, u],
                [t, H, y, z, w, v],
                [m, y, mm, mn, qm, um],
                [n, z, mn, nn, qn, un],
                [q, w, qm, qn, G, F],
                [u, v, um, un, F, J],
            ]
        )
    s.pos.extend([qm - t, un - t, 10 * (r - q - u) - m - n + qm + qn + um + un - t])
    h, k = d
    # 10 l <= 9 M <= 10 h, accounting for the defects on both sides.
    l, j = max(0, h + 9 - b), max(0, k + 9 - c)
    s.pos.append(90 * (h + l) * m - 81 * mm - 100 * h * l * r)
    for x, y in ((q, qm), (u, um), (r - q - u, m - qm - um)):
        s.pos.extend([10 * h * x - 9 * y, 9 * y - 10 * l * x])
    for i, sign in ((h, 1), (l, -1)):
        for f, eps in ((k, 1), (j, -1)):
            s.pos.append(
                (sign * eps) * (100 * i * f * r - 90 * (f * m + i * n) + 81 * mn)
            )


def edges(s, degrees):
    """Accumulate the G tables, signing the reversal on V,z."""
    G = {(o, d): matrix(5, lambda i, j: Form()) for o in s.views for d in degrees[o]}
    tables, residual = {}, {}
    for o, view in s.views.items():
        a, b, c = o
        for d in degrees[o]:
            residual[o, d] = (b - 9) * (
                100 * root(s, o, d, "r") - 90 * root(s, o, d, "t")
            )
        for p in view.rows(1):
            if not p.edges:
                continue
            d, h = p.degree(), p.degree(1)
            key, rev = (o, d, h), ((b, a, c), h, d)
            assert key not in tables
            lead = (100 * square(view, p), 10 * p.g[1][2], product(view, p))

            def value(i, j, lead=lead, key=key, rev=rev):
                if max(i, j) < 2:
                    return lead[i + j]
                # On reversing an edge (y,r,U,V,z) becomes (y,r,U,-z,-V)
                # up to simultaneous conjugation, which fixes the real Gram.
                flip = (0, 1, 2, 4, 3)
                fwd = (*key, *sorted((i, j)))
                back = (*rev, *sorted((flip[i], flip[j])))
                sign = -1 if back < fwd and (i < 3) != (j < 3) else 1
                return (100 * sign) * s.var("inc_edge", *min(fwd, back))

            g = tables[key] = matrix(5, value)
            cov = 100 * p.r - 90 * (p.g[1][1] + p.g[2][2]) + 81 * lead[2]
            residual[o, d].add(cov, -b)
            if key <= rev:
                s.blocks.append(g)
                s.pos.append(cov - quad(g, (1, -9, -4, -4, 4)))
            for i, row in enumerate(g):
                for j, x in enumerate(row):
                    G[o, d][i][j].add(x, b)
    s.incidence_edges = tables
    return G, residual


def commutator(s, o, d, G, residual):
    """Three complementary projections and the tie to operator words."""
    rev = other(o, d)
    h, j = G[o, d], G[rev]

    def col(*key):
        return [100 * root(s, *key, k) for k in ("q", "K", "C")] + [
            100 * word(s, *key, w) for w in ("bacb", "babc")
        ]

    q, K, V, a, b = col(o, d)
    q1, K1, V1, a1, b1 = col(*rev)
    r, U, X, k = (100 * root(s, o, d, u) for u in ("r", "U", "X", "k"))
    p, w = (10 * root(s, o, d, u) for u in ("t", "w"))
    s.eq.extend(
        [4 * (a + b) - k + 9 * w - 9 * p, h[0][2] - q + K, h[0][3] + U, h[0][4] - V]
    )
    if (o, d) <= rev:
        left, right = K + U - q, K1 + U - q1
        g = [
            [r - q - q1, -1 * p, left, right, -1 * V, -1 * V1],
            [-1 * p, p, Form(), Form(), p, p],
            [left, Form(), q - K, -1 * U, V - a, -1 * b],
            [right, Form(), -1 * U, q1 - K1, -1 * b1, V1 - a1],
            [-1 * V, p, V - a, -1 * b1, V, X],
            [-1 * V1, p, -1 * b, V1 - a1, X, V1],
        ]
        for table, perm in ((h, (0, 1, 2, 3, 4)), (j, (0, 1, 3, 2, 5))):
            for i in range(1, 5):
                for k in range(1, 5):
                    g[perm[i]][perm[k]] = g[perm[i]][perm[k]] - table[i][k]
        s.blocks.append(g)

    n = [[None] * 5 for _ in range(5)]
    n[0] = [V1, p, -1 * b, V1 - a1, X]
    n[1] = [p, p - h[1][1], -1 * h[1][2], -1 * h[1][3], p - h[1][4]]
    words = {2: (("b", 1), ("ab", -1)), 3: (("c", 1), ("ac", -1)), 4: (("cb", 1),)}
    for i in range(2, 5):
        for k in range(2):
            n[i][k] = n[k][i]
        for k in range(i, 5):
            n[i][k] = n[k][i] = 100 * s.var("inc_nonedge", o, d, i, k)
            full = total(
                (100 * l * f) * word(s, o, d, x[::-1] + "b" + y)
                for x, l in words[i]
                for y, f in words[k]
            )
            s.eq.append(n[i][k] + h[i][k] - full)
    s.blocks.append(n)
    s.pos.append(residual[o, d] - quad(n, (4, -9, -4, -4, 4)))
    g = [
        [r - q, q1, K - q, U, -1 * V],
        [q1, q1 - V1, b - U, q1 - K1 - V1 + a1, -1 * X],
        [K - q, b - U, q - K, -1 * U, V - a],
        [U, q1 - K1 - V1 + a1, -1 * U, q1 - K1, -1 * b1],
        [-1 * V, -1 * X, V - a, -1 * b1, V],
    ]
    for i in range(2, 5):
        for k in range(2, 5):
            g[i][k] = g[i][k] - n[i][k] - h[i][k]
    s.blocks.append(g)
    return n


def flip(i):
    return 0 if i == 0 else 1 + ((i - 1) ^ 1)


def projected(s, o, d, G):
    """Compress (f,n,m,Bf,Cf,Cn,Bm,CBf,BCf) to the root context."""
    import twice

    view = s.views[o]
    swapped = other(o, d)
    h, k = G[o, d], G[swapped]
    start = len(view.blocks)
    twice.root(view, d, s.views[swapped[0]])
    old = view.blocks[start]
    del view.blocks[start:]
    T = matrix(9, lambda i, j: 10 * old[i][j])
    s.eq.append(h[1][4] - T[1][7])

    # The state coefficients times ten are t, M or M'.
    mass = (0, 1, 2, 0, 0, 1, 2, 0, 0)
    moments = {
        (0, 0): root(s, o, d, "second"),
        (0, 1): root(s, o, d, "y"),
        (0, 2): root(s, *swapped, "y"),
        (1, 1): root(s, o, d, "mass2"),
        (1, 2): root(s, o, d, "mass_mix"),
        (2, 2): root(s, *swapped, "mass2"),
    }
    P = matrix(9, lambda i, j: moments[tuple(sorted((mass[i], mass[j])))])
    s.eq.append(h[1][1] - P[0][1])

    def value(i, j):
        i, j = sorted((i, j))
        if i == 0:
            return T[i][j]
        if i in (1, 2) and j in (3, 4):
            return T[i][j] - (h if i == 1 else k)[1][2 + int(j != i + 2)]
        key = min((o, d, i, j), (*swapped, *sorted((flip(i), flip(j)))))
        return 100 * s.var("inc_A", *key)

    A = matrix(9, value)
    if (o, d) <= swapped:
        # Same-context groups lie in A. Drop the repeated first column.
        mat = [[10 * x for x in row[:-1]] for row in old[:-1]]
        for i in range(9):
            mat[i][:9] = A[i]
        s.blocks.append(mat)
        s.blocks.append(matrix(9, lambda i, j: A[i][j] - P[i][j]))
        s.blocks.append(matrix(8, lambda i, j: T[i + 1][j + 1] - A[i + 1][j + 1]))

    R = {
        (i, j): T[i][j]
        + 4 * T[i + 4][j + 4]
        - 2 * (T[i + 4][j] + T[i][j + 4])
        + 4 * (A[i + 4][j] + A[i][j + 4])
        - 9 * P[i][j]
        for i in range(1, 5)
        for j in range(1, 5)
    }
    # Trace on B, the occupied part, and its orthogonal complement.
    b, m = o[1], d[0]
    aa, bb = cap(view, d)
    q, qm, r, t = (root(s, o, d, i) for i in ("q", "qm", "r", "t"))
    s.blocks.append(
        [[(b - 9) * (T[i][j] - P[i][j]) - R[i, j] for j in (1, 3)] for i in (1, 3)]
    )
    x = m * T[1][1] - 9 * P[1][1] - R[1, 1]
    y = m * T[1][3] - 9 * P[1][3] - R[1, 3]
    u = aa * (10 * m * q - 9 * qm) - bb * R[3, 3]
    s.blocks.append([[bb * x, bb * y], [bb * y, u]])
    l = b - 9 - m
    s.pos.append(100 * l * r + (9 - l) * T[1][1] - 9 * P[1][1] - R[1, 1])

    if (o, d) <= swapped:
        W = {0: "", 3: "b", 4: "c", 7: "cb", 8: "bc"}

        def upper(i, j, outside):
            x, y = W[i][::-1], W[j]
            comp = word(s, o, d, x + "a" + y)
            if outside:
                return 10 * aa * (word(s, o, d, x + y) - comp) - bb * (
                    T[i][j] - A[i][j]
                )
            return aa * (10 * comp - t) - bb * (A[i][j] - P[i][j])

        for outside in (False, True):
            cols = [i for i in W if i or not outside]
            s.blocks.append([[upper(i, j, outside) for j in cols] for i in cols])

        # Residual columns by degree, retaining both sides before taking sums.
        q1, K1, w1 = (root(s, *swapped, u) for u in ("q", "K", "w"))
        K, U, w = (root(s, o, d, u) for u in ("K", "U", "w"))
        D = T[1][1] - A[1][1] + T[2][2] - A[2][2]
        for z in (1, -1):
            x = 3 * (h[1][2] + k[1][2] + z * (h[1][3] + k[1][3]))
            y = 100 * (q - K + q1 - K1 - 2 * z * U)
            s.blocks.append([[D - 2 * z * A[1][2], x], [x, y]])
        B, C = (2 * (g[1][2] + g[1][3]) for g in (h, k))
        H = 20 * (w + w1) - 10 * t - 3 * P[0][0]
        s.blocks.append(
            [
                [T[1][1] - A[1][1], -1 * A[1][2], Form(), B],
                [-1 * A[1][2], T[2][2] - A[2][2], Form(), C],
                [Form(), Form(), 10 * t - P[0][0], H],
                [B, C, H, 10 * t - 9 * P[0][0]],
            ]
        )
    return T, A, R


def joins(s, degrees, parts, N):
    """All changes of root use sums normalized only over physical orders."""
    S = {}
    F = {}
    for o, deg in degrees.items():
        a = o[0]
        T, A = (
            [
                [a * total(parts[o, d][k][i][j] for d in deg) for j in range(9)]
                for i in range(9)
            ]
            for k in (0, 1)
        )
        R = {(1, j): a * total(parts[o, d][2][1, j] for d in deg) for j in (1, 2)}
        S[o] = T, A, R
        F[o] = [
            [a * total(N[o, d][i][j] for d in deg) for j in range(5)] for i in range(5)
        ]
    for o in s.views:
        a, b, c = o
        rev, cross, swap = (b, a, c), (b, c, a), (c, b, a)
        T, A, R = S[o]
        s.eq.extend([A[3][5] - S[rev][1][1][8], A[3][6] - S[swap][0][6][7]])

        # Expand n in events of B. Diagonal terms use the root in B
        # and off-diagonal ones a pair of distinct events in B.
        mass = a * total(root(s, o, d, "mass2") for d in degrees[o])
        mix = a * total(root(s, o, d, "mass_mix") for d in degrees[o])
        d0, B, C, diag = (Form() for _ in range(4))
        for d in degrees[rev]:
            w = b * d[0]
            d0.add(root(s, rev, d, "t"), 10 * w)
            B.add(root(s, rev, d, "w"), 10 * w)
            C.add(root(s, *other(rev, d), "w"), 10 * w)
            diag.add(root(s, rev, d, "second"), w)
        req = d0 - 9 * diag
        mass.add(diag, -1)
        for p in s.views[rev].rows(0):
            w = b * (b - 1) * p.counts[1][2]
            if not w:
                continue
            prod = pair(s, rev, p, "product")
            mass.add(prod, -w)
            B.add(p.inner([2], p.proj(0, 1)), 10 * w)
            C.add(p.inner([2], p.proj(0, 2)), 10 * w)
            h = p.inner(p.proj(0, 1), p.proj(1, 2))
            k = p.inner(p.proj(0, 2), p.proj(1, 1))
            req.add(40 * (h + k) - 9 * prod, w)
        s.eq.extend([mass, d0 - T[1][1], B - A[1][1], C - T[1][5], req - R[1, 1]])

        # For different endpoints in B and C, root the two-neighbour
        # expansion at their common neighbour in A.
        x, y, z = Form(), Form(), Form()
        for p in s.views[cross].rows(1):
            m = p.counts[2][2]
            if m:
                assert not p.edges
                prod = pair(s, cross, p, "product")
                w = b * c * m
                x.add(p.inner([2], p.proj(0, 2)), 10 * w)
                y.add(prod, w)
                z.add(prod, w * m)
        e, alpha, beta = T[5][6], A[1][6], A[2][5]
        s.eq.extend([mix - y, A[1][2] - x, R[1, 2] - 4 * (e + alpha + beta) + 9 * y])
        last = [x, y, -1 * e, x - alpha, beta]
        s.blocks.append([row + [v] for row, v in zip(F[cross], last)] + [last + [z]])

        # Nonedge reversal (w,r,U,V,z) -> (w,r,U,w-z,w-V).
        if o <= rev:
            flip = (
                ((0, 1),),
                ((1, 1),),
                ((2, 1),),
                ((0, 1), (4, -1)),
                ((0, 1), (3, -1)),
            )
            for i, left in enumerate(flip):
                for j, right in enumerate(flip[: i + 1]):
                    t = total(m * n * F[rev][h][k] for h, m in left for k, n in right)
                    s.eq.append(F[o][i][j] - t)


def apply(s):
    """Append all four families. Expose oriented tables for pair charges."""
    degrees = {
        o: sorted({p.degree() for p in v.pairs.values()}) for o, v in s.views.items()
    }
    G, residual = edges(s, degrees)
    N, parts = {}, {}
    for o, deg in degrees.items():
        for d in deg:
            adjacent(s, o, d)
            N[o, d] = commutator(s, o, d, G, residual)
            parts[o, d] = projected(s, o, d, G)
    # Twice moments are named by ordered view. Enforce the B,C symmetry
    # explicitly even when only one projected block is needed.
    for key, (T, A, _) in parts.items():
        rev = other(*key)
        if key <= rev:
            for i in range(9):
                for j in range(i + 1):
                    s.eq.append(T[i][j] - parts[rev][0][flip(i)][flip(j)])
    joins(s, degrees, parts, N)
    s.incidence_G, s.incidence_N = G, N
    s.incidence_parts = parts
