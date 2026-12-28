"""Projected incidence Gram. Apply after incidence.apply(s,G,N).
Variables are entries of Gram matrices of vectors with norm at most one,
averaged over the six orders and ten roots, hence of magnitude <=1.
"""

import twice
from coupled import pair_names
from curvature import tables
from model import Form, total

from d19 import cap


def flip(i):
    return 0 if i == 0 else 1 + ((i - 1) ^ 1)


def apply(s, G, N, aux, entry=None, *, enhanced=True):
    q, _, r, t, *_ = tables(s)
    B, a, C, d, e, b, c = aux
    A1, A2, HH, HX, C1 = Form(), Form(), Form(), Form(), Form()
    joins = [Form(), Form()]
    req = 10 * d
    for p in s.rows(0):
        m = p.counts[1][2]
        if not m:
            continue
        label, _ = pair_names(p, 0)
        prod = 2 * s.var("four", "product", (0, label))
        h = p.inner(p.proj(0, 1), p.proj(1, 2))
        k = p.inner(p.proj(0, 2), p.proj(1, 1))
        req.add(40 * (h + k) - 9 * prod, 9 * m)
    for h in sorted(G):
        j = h[::-1]
        req.add(s.var("d19", "half_second", min(h, j)), -18 * h[0])
        if h > j:
            continue
        f = 2 if h < j else 1
        T, A, R = build_degree(s, h, G, entry, enhanced, q, r, t)
        # Reverse the marked edge in these two global identities.
        joins[0].add(A[3][5] - A[1][8]).add(A[4][6] - A[2][7], f - 1)
        joins[1].add(A[3][6] - T[6][7]).add(A[4][5] - T[5][8], f - 1)
        A1.add(A[1][1]).add(A[2][2], f - 1)
        A2.add(A[1][2], f)
        C1.add(T[1][5]).add(T[2][6], f - 1)
        HH.add(R[1, 1]).add(R[2, 2], f - 1)
        HX.add(R[1, 2], f)
    s.eq.extend(joins)
    s.eq.extend([A1 - B, A2 - a, C1 - C, HH - req])
    # On nonedges sum m r z = E_X sum_i <A N_B, B N_C>.
    g = [[total(M[i][j] for M in N.values()) for j in range(5)] for i in range(5)]
    alpha = HX - 40 * e + 90 * b
    last = [80 * a, 80 * b, -80 * e, 80 * a - alpha, alpha]
    s.blocks.append([[80 * x for x in row] + [v] for row, v in zip(g, last)] + [last + [80 * c]])


def build_degree(s, h, G, entry, enhanced, q, r, t):
    j = h[::-1]
    f = 2 if h < j else 1
    start = len(s.blocks)
    twice.root(s, h)
    old = s.blocks[start]
    del s.blocks[start:]
    # Order f,N_B,N_C,Bf,Cf,CN_B,BN_C,CBf,BCf.
    T = [row[:9] for row in old[:9]]

    def coef(i, j):
        # state components for f,U,V,Z,W are p; for N_B,Y are m_B.
        def mass(i):
            return i if i in (1, 2) else (i - 4 if i in (5, 6) else 0)

        a, b = sorted((mass(i), mass(j)))
        z = h if b == 1 else h[::-1]
        if not b:
            return 2 * s.var("d19", "half_second", h)
        if not a:
            return 10 * G[z][1][1]
        if a == b:
            return 64 * s.var("four", "mass2", z)
        return 64 * s.var("four", "mass_mix", h)

    P = [[coef(i, k) for k in range(9)] for i in range(9)]

    def val(i, k):
        i, k = sorted((i, k))
        if not i:
            return T[i][k]
        if i in (1, 2) and k in (3, 4):
            z = h if i == 1 else j
            return T[i][k] - G[z][1][2 + int(k != i + 2)]
        if h == j:
            i, k = min((i, k), tuple(sorted((flip(i), flip(k)))))
        return 10 * s.var("four", "incA", h, i, k)

    A = [[val(i, k) for k in range(9)] for i in range(9)]
    # A-compression, its state-free part, and orthogonal complement.
    mat = [row[:] for row in old[:-1]]
    for k, row in enumerate(mat):
        del row[-1]
        if k < 9:
            row[:9] = A[k]
    s.blocks.append(mat)
    s.blocks.append([[10 * A[i][k] - P[i][k] for k in range(9)] for i in range(9)])
    s.blocks.append([[T[i][k] - A[i][k] for k in range(1, 9)] for i in range(1, 9)])
    # HS and mixed incidence sums.
    I = [1, 2, 3, 4]
    R = {}
    for i in I:
        for k in I:
            R[i, k] = (
                10
                * (
                    T[i][k]
                    + 4 * T[i + 4][k + 4]
                    - 2 * (T[i + 4][k] + T[i][k + 4])
                    + 4 * (A[i + 4][k] + A[i][k + 4])
                )
                - 9 * P[i][k]
            )
    # Trace bounds for S² on the context and the occupied neighbourhood.
    aa, bb = cap(h, enhanced)
    for i, z in [(1, h), (2, j)][:f]:
        Y = [i, i + 2]
        s.blocks.append([[10 * T[l][k] - P[l][k] - R[l, k] for k in Y] for l in Y])
        m = z[0]
        x = 10 * m * T[i][i] - 9 * P[i][i] - R[i, i]
        y = 10 * m * T[i][i + 2] - 9 * P[i][i + 2] - R[i, i + 2]
        lm = 8 * s.var("four", "qm", z, 1)
        u = aa * (10 * m * q[z] - 9 * lm) - bb * R[i + 2, i + 2]
        s.blocks.append([[bb * x, bb * y], [bb * y, u]])
        s.pos.append(100 * (1 - m) * r[z] + 10 * (8 + m) * T[i][i] - 9 * P[i][i] - R[i, i])
    # Feed weighted moments through both parts of the unweighted Gram.
    if entry is not None:
        W = {0: "", 3: "b", 4: "c", 7: "cb", 8: "bc"}

        def upper(i, k, comp):
            x, y = W[i][::-1], W[k]
            g = entry(h, x + "a" + y)
            if comp:
                return aa * (entry(h, x + y) - g) - bb * (T[i][k] - A[i][k])
            return aa * (10 * g - t[h]) - bb * (10 * A[i][k] - P[i][k])

        for comp in [False, True]:
            order = [i for i in W if i or not comp]
            s.blocks.append([[upper(i, k, comp) for k in order] for i in order])
    return T, A, R
