"""Direct labelled values for the defect, frame, total, wedge, centered and marks rows.
Every matrix is rebuilt from explicit vectors (operators applied to coefficient columns),
never from the expansions in the notes."""
from collections import defaultdict
from itertools import combinations
import numpy as np
import core
from rows_a import Tally, gram, orders   # noqa: F401
from unequal import Form

import joint_defect_pair
import joint_five_marks
import joint_five
import review_joint_defect
import review_joint_frame
import review_joint_total
import review_joint_wedge
import review_joint_centered
from joint_spectral import bounds


def cross(D, X, Y):
    """Real part of X^* G Y for lists of columns."""
    return (np.array(X).conj() @ D.G @ np.array(Y).T).real


def E(D, x):
    return x - D.J(x)


# ---------------------------------------------------------------- joint_defect_pair:34
def check_defect_pair(D, s, V, T, real=False):
    for o, v in s.views.items():
        a, b, c = o
        nord = len(D.orders[o])
        for (dest, edge, n), rows in ((k[1:], r) for k, r in V.facts.items() if k[0] == o):
            p = v.pairs[(0, dest), ((0, 1),) if edge else (), n]
            tot = 0.0
            for q, i, j, _ in rows:
                x = D.Sop(D.f(i)) / np.sqrt(D.p[i])
                y = D.f(j) / np.sqrt(D.p[j])
                Ey = E(D, y)
                det = D.re(x, x) * D.re(Ey, Ey) - abs(D.dot(Ey, x)) ** 2
                if real:
                    T.nonneg(det, "defect pair")
                tot += 100 * det
            tot /= nord * a * (b if dest else a - 1)
            T.same(V(joint_defect_pair.slack(s, o, p)), tot, ("defect pair", o, dest, edge, n))


# ---------------------------------------------------------------- review_joint_defect:60,61
def check_defect(D, s, V, T, real=False):
    out = {}
    for o, view in s.views.items():
        a, b, c = o
        qs, w = orders(D, o)
        for d in sorted({p.degree() for p in view.rows(0)}):
            blocks, slacks = review_joint_defect.defect(s, o, d)
            want = [np.zeros((2, 2)), np.zeros((2, 2))]
            scal = np.zeros(2)
            for A, B, C in qs:
                for i in D.ctx[A]:
                    if D.deg(i, B, C) != d:
                        continue
                    f = D.f(i)
                    L = sorted(D.L(i, B))
                    U = {j: (D.f(j), D.P([j], f)) for j in L}

                    def forms(X):
                        SX = [D.Sop(x) for x in X]
                        EX = [E(D, x) for x in X]
                        h = 100 * cross(D, SX, SX)
                        return h, (b - 9) * 100 * cross(D, EX, EX) - h
                    for j, k in combinations(L, 2):
                        for M, t in zip(want, forms([x - y for x, y in zip(U[j], U[k])])):
                            M += w / a * t
                    for j, k in combinations(sorted(D.sym[B] - set(L)), 2):
                        for r, t in enumerate(forms([D.f(j) - D.f(k)])):
                            scal[r] += w / a * t[0, 0]
            for M, block in zip(want, blocks):
                got = V.mat(block)
                T.same(got, M, ("review defect", o, d))
                if real:
                    T.nonneg(np.linalg.eigvalsh(got).min(), "defect eig")
            T.same([V(x) for x in slacks], scal, ("review defect outside", o, d))
            if real:
                T.nonneg(min(V(x) for x in slacks), "defect outside")
            out[o, d] = want[0]
    return out


# ---------------------------------------------------------------- review_joint_frame:76
def check_frame(D, s, V, T, real=False):
    old = len(s.blocks)
    out = review_joint_frame.apply(s, V.base)
    del s.blocks[old:]
    high = bounds(D.shape)[0]
    for (o, d), (G, F) in out.items():
        a, b, c = o
        qs, w = orders(D, o)
        want = np.zeros((6, 6))
        for A, B, C in qs:
            for i in D.ctx[A]:
                if D.deg(i, B, C) != d:
                    continue
                f = D.f(i)
                U = {j: (D.f(j), D.P([j], f)) for j in D.L(i, B)}
                for j, k in combinations(sorted(U), 2):
                    Y = [x - y for x, y in zip(U[j], U[k])]
                    cols = [D.P(X, y) - D.J(y) for X in (B, A, C) for y in Y]
                    want += w / a * 100 * cross(D, cols, cols)
        got = V.mat(G)
        T.same(got, want, ("frame", o, d))
        K = np.array([[(high * (i // 2 == j // 2) - 20) * want[i, j] for j in range(6)] for i in range(6)])
        T.same(V.mat(F), K, ("frame cap", o, d))
        if real:
            T.nonneg(np.linalg.eigvalsh(got).min(), "frame eig")
            T.nonneg(np.linalg.eigvalsh(V.mat(F)).min(), "frame cap eig")
    # without the base argument the module rebuilds the labels itself
    again = review_joint_frame.apply(s)
    del s.blocks[old:]
    for k in out:
        for x, y in zip(out[k], again[k]):
            T.same(V.mat(x), V.mat(y), "frame without base")


# ---------------------------------------------------------------- review_joint_total:53
def check_total(D, s, V, T, real=False):
    high = bounds(D.shape)[0]
    old = len(s.blocks)
    out = review_joint_total.apply(s)
    del s.blocks[old:]
    for (o, d, size), block in out.items():
        a, b, c = o
        qs, w = orders(D, o)
        want = np.zeros((size, size))
        for A, B, C in qs:
            for i in D.ctx[A]:
                if D.deg(i, B, C) != d:
                    continue
                L = V.R((A, B, C), i)
                if size == 8:
                    r = [E(D, x) for x in L[1:]]
                    side = [B, C, B, C, C, B, C, B]
                    for x, X in zip(r, side):        # columns lie in the stated context
                        y = D.P(X, x) - x
                        assert abs(D.G @ y).max() < 1e-10
                    # minimum over y of H(|u|^2+|v|^2+|y|^2) - 20 |u+v+y|^2, times H-20,
                    # evaluated with y = 20 A' w / (H-20)
                    u = [x if X == B else 0 * x for x, X in zip(r, side)]
                    v = [x if X == C else 0 * x for x, X in zip(r, side)]
                    y = [20 / (high - 20) * E(D, D.P(A, x)) for x in r]
                    total = [p + q for p, q in zip(r, y)]
                    M = high * (cross(D, u, u) + cross(D, v, v) + cross(D, y, y)) - 20 * cross(D, total, total)
                    want += w / a * 100 * (high - 20) * M
                else:
                    X = L[:5]
                    Z = [D.P(A, D.Sop(x)) for x in X]
                    e = [E(D, x) for x in X]
                    want += w / a * 100 * ((a - 9) * cross(D, e, e) - cross(D, Z, Z))
        got = V.mat(block)
        T.same(got, want, ("total", o, d, size))
        if real:
            T.nonneg(np.linalg.eigvalsh(got).min(), f"total eig {size}")


# ---------------------------------------------------------------- review_joint_wedge:47
def check_wedge(D, s, V, T, real=False):
    for o, v in s.views.items():
        a, b, c = o
        nord = len(D.orders[o])
        for (dest, edge, n), rows in ((k[1:], r) for k, r in V.facts.items() if k[0] == o):
            if dest:
                continue
            p = v.pairs[(0, 0), (), n]
            want = np.zeros((2, 2))
            for q, i, j, _ in rows:
                x, y = D.f(i) / np.sqrt(D.p[i]), D.f(j) / np.sqrt(D.p[j])
                A, B, C_, D_ = E(D, x), D.Sop(x), E(D, y), D.Sop(y)

                def wedge(u1, u2, w1, w2):
                    return D.dot(u1, w1) * D.dot(u2, w2) - D.dot(u1, w2) * D.dot(u2, w1)
                P, R, TT, Q = (A, C_), (A, D_), (B, C_), (B, D_)
                k = 9
                # (P, sqrt k R) and (-k Q, sqrt k T)
                m = np.array([[wedge(*P, *P) + k * wedge(*R, *R),
                               -k * wedge(*P, *Q) + k * wedge(*R, *TT)],
                              [0, k * k * wedge(*Q, *Q) + k * wedge(*TT, *TT)]])
                m[1, 0] = np.conj(m[0, 1])
                want += 100 * m.real
                if real:
                    T.nonneg((m[0, 0] + m[1, 1] - 2 * m[0, 1]).real, "wedge pointwise")
            want /= nord * a * (a - 1)
            M = review_joint_wedge.matrix(s, o, p)
            T.same(V.mat(M), want, ("wedge", o, n))
            r = M[0][0] + M[1][1] - 2 * M[0][1]
            T.same(V(r), want[0, 0] + want[1, 1] - 2 * want[0, 1], "wedge row")


# ---------------------------------------------------------------- review_joint_centered:122
def check_centered(D, s, V, T, real=False):
    seen = defaultdict(int)
    for key, block in review_joint_centered.rows(s):
        kind, o, lab = key
        a, b, c = o
        nord = len(D.orders[o])
        got = V.mat(block)
        seen[kind] += 1
        if kind == "same":
            want = np.zeros((6, 6))
            for q, i, j, _ in V.facts[o, 0, False, lab]:
                cols = [E(D, x) for k in (i, j) for x in (D.f(k), D.P(q[1], D.f(k)), D.P(q[2], D.f(k)))]
                want += 100 * cross(D, cols, cols)
            want /= nord * a * (a - 1)
        else:
            want = np.zeros((4, 4))
            d, h = lab
            for (oo, dest, edge, n), rows in V.facts.items():
                if oo != o or not dest or edge != (kind == "edge"):
                    continue
                for q, i, j, _ in rows:
                    if D.deg(i, q[1], q[2]) != d or D.deg(j, q[0], q[2]) != h:
                        continue
                    cols = [y for k in (i, j) for y in (E(D, D.P(q[2], D.f(k))), D.Sop(D.f(k)))]
                    want += 100 * cross(D, cols, cols)
            want /= nord * (a * b if kind == "edge" else 1)
        T.same(got, want, ("centered", key))
        if real:
            T.nonneg(np.linalg.eigvalsh(got).min(), "centered eig " + kind)
    T.least["centered blocks"] = dict(seen)


# ---------------------------------------------------------------- joint_five_marks
def family(D, i, g):
    """Membership of the physical event i, from the definitions in the plan (31 events only)."""
    side = core.SIDE[i]
    if side == 2:
        return g == "X" and 5 in D.deg(i, 0, 1)
    other = 1 - side
    return (g == "Y" and D.deg(i, 2) == (5,)) or (g == "Z" and D.deg(i, other) == (5,))


def marks(D, i, q):
    f = D.f(i)
    t = 10 * D.p[i]
    B, C = q[1], q[2]
    m, n = 10 * D.p[list(D.L(i, B))].sum(), 10 * D.p[list(D.L(i, C))].sum()
    u, v = (10 * D.re(D.P(X, f), D.P(X, f)) for X in (B, C))
    return np.array([1, t, t * t, m, n, u, v])


def classes(s):
    for o, view in s.views.items():
        for d in sorted({p.degree() for p in view.rows(0)}):
            yield o, d


def upper_cap(o, d):
    from joint_screen import upper
    return upper(o, d)


def pointwise(D, o, d, q, i):
    """The nonnegative expressions of JOINT_FIVE_MARKS.md at one root, before the weight, as a
    dictionary name -> value or matrix. Rebuilt from vectors. First component: scalar rows in
    the order of _positive, second: matrices in the same order, for hidden = subset of {0,1}."""
    f = D.f(i)
    psi = D.psi
    r, t, h, m, n, u, v = marks(D, i, q)
    a, b, c = o
    P, Q = upper_cap(o, d).as_integer_ratio()
    LB, LC = D.L(i, q[1]), D.L(i, q[2])
    PB = [D.P(LB, psi), D.P(LB, f)]
    PC = [D.P(LC, psi), D.P(LC, f)]
    P0 = [psi - PB[0] - PC[0], f - PB[1] - PC[1]]
    return dict(t=t, m=(m, n), z=(u, v), P=P, Q=Q, PB=PB, PC=PC, P0=P0)


def check_marks(D, s, V, T, case=None):
    """All rows of apply(s, case), the seven weighted marks first."""
    counts = {g: sum(family(D, i, g) for i in range(D.n)) for g in "XYZ"}
    active = [g for g in "XYZ" if counts[g]]
    case = "".join(active)
    if not case:
        T.least["marks case"] = "34 (no rows)"
        return
    pos, blocks, eq = len(s.pos), len(s.blocks), len(s.eq)
    joint_five_marks.apply(s, case)
    new_pos, new_blocks = s.pos[pos:], s.blocks[blocks:]
    del s.pos[pos:], s.blocks[blocks:]
    assert len(s.eq) == eq
    ip = ib = 0
    hidden_seen = defaultdict(int)
    for o, view in s.views.items():
        a, b, c = o
        for d in sorted({p.degree() for p in view.rows(0)}):
            if (o, d) > ((o[0], o[2], o[1]), d[::-1]):
                continue
            weights = joint_five_marks._weights(s, o, d, case, {})
            for g in weights:
                roots = [(q, i) for q, i in V.roots.get((o, d), [])]
                L = counts[g] - 1
                want = sum(L * marks(D, i, q) for q, i in roots) / (len(D.orders[o]) * a) if roots else np.zeros(7)
                hide = []
                for k, form in enumerate(weights[g]):
                    if form is None:
                        hide.append(k - 5)
                    else:
                        T.same(V(form), want[k], ("weighted mark", o, d, g, k))
                hidden_seen[tuple(hide)] += 1
                # my own list of rows for this class, summed over the roots
                scal, mats = [], []
                for q, i in roots:
                    e = pointwise(D, o, d, q, i)
                    x, y = my_positive(o, d, e, hide)
                    scal.append(L * np.array(x))
                    mats.append([L * np.array(z) for z in y])
                if not roots:   # class of the catalogue without roots in this example: every row has to vanish
                    P, Q = upper_cap(o, d).as_integer_ratio()
                    x, y = my_positive(o, d, dict(t=0.1, m=(1.0, 1.0), z=(0.1, 0.1), P=P, Q=Q), hide)
                    scal.append(0 * np.array(x)); mats.append([0 * np.array(z) for z in y])
                den = len(D.orders[o]) * a
                scal = sum(scal) / den
                mats = [sum(z[k] for z in mats) / den for k in range(len(mats[0]))]
                got = [V(x) for x in new_pos[ip:ip + len(scal)]]
                ip += len(scal)
                T.same(got, scal, ("marks scalar", o, d, g))
                for M in mats:
                    T.same(V.mat(new_blocks[ib]), M, ("marks matrix", o, d, g))
                    ib += 1
    assert ip == len(new_pos) and ib == len(new_blocks), (ip, len(new_pos), ib, len(new_blocks))
    T.least["marks case"] = case, dict(hidden_seen)


def my_positive(o, d, e, hide):
    """The scalar and matrix tests of the note at one root, in the order in which they are coded."""
    a, b, c = o
    t, P, Q = e["t"], e["P"], e["Q"]
    D = e["D"] if "D" in e else None
    scal = [P - Q * t, t * (P - Q * t)]
    mats = [[[1, t], [t, t * t]]]
    if a == 10:
        fl = 9000 * t - 2431
        scal += [fl, fl * (P - Q * t)]
    sect = []
    for side in (0, 1):
        k, size, mass = d[side], o[side + 1], e["m"][side]
        scal += [10 * k - 9 * mass, 9 * mass - 10 * max(0, k + 9 - size)]
        if size == 10:
            missed = o[2 - side] - d[1 - side]
            scal.append(5 * max(1, missed - 1) - 9 * t - 3 * mass)
        if side in hide:
            sect.append(side)
        else:
            z = e["z"][side]
            mats.append([[mass, t], [t, z]])
            scal.append(10 * min(9, k) * z - 9 * t * t)
    # remaining sectors: the complement always, the hidden lists first
    G = np.zeros((len(sect) + 2, len(sect) + 2))
    ks, zsum = [], 0.0
    for j, side in enumerate(sect):
        G[j, j] = e["m"][side]
        G[j, -1] = G[-1, j] = t
        ks.append(min(9, d[side]))
        zsum += e["z"][side]
    G[-2, -2] = 10 - e["m"][0] - e["m"][1]
    G[-2, -1] = G[-1, -2] = t
    zsum += t - e["z"][0] - e["z"][1]
    G[-1, -1] = zsum
    ks.append(min(9, b + c - 9 - sum(d)))
    mats.append(G)
    lcm = np.lcm.reduce(ks)
    scal.append(10 * lcm * zsum - 9 * sum(lcm // k for k in ks) * t * t)
    return scal, mats


def check_contacts(D, s, V, T):
    """joint_five_marks.py:158 and :159"""
    o = (10, 10, 11)
    a, b, c = o
    if D.shape != o:
        return
    old = len(s.blocks)
    joint_five_marks.contacts(s)
    new = s.blocks[old:]
    del s.blocks[old:]
    k = 0
    qs = D.orders[o]
    for d in sorted({p.degree() for p in s.views[o].rows(0)}):
        for side in (0, 1):
            ex = joint_five_marks._excess(s, o, d, side)
            W1, W2 = np.zeros((2, 2)), np.zeros((3, 3))
            want = np.zeros(7)
            for q, i in V.roots[o, d]:
                A, B, C = q
                H = q[side]
                L = sum(len(D.L(j, H)) - 3 for j in D.ctx[C])
                assert L == sum(len(D.L(j, C)) for j in D.ctx[H]) - 33
                want += L * marks(D, i, q)
                f = D.f(i)
                LB, LC = D.L(i, B), D.L(i, C)
                state, root = D.P(LC, D.psi), D.P(LC, f)
                P0 = lambda x: x - D.P(LB, x) - D.P(LC, x)          # noqa: E731
                for j in D.ctx[C]:
                    wt = len(D.L(j, H)) - 3
                    x, y = (state, root) if j not in LC else (D.P(LC - {j}, D.psi), D.P(LC - {j}, f))
                    W1 += wt * 10 * cross(D, [x, y], [x, y])
                    cols = [-P0(D.psi), P0(f), P0(D.f(j))]
                    W2 += wt * 10 * cross(D, cols, cols)
            den = len(qs) * a
            T.same([V(x) for x in ex], want / den, ("excess marks", d, side))
            T.same(V.mat(new[k]), W1 / den, ("contact list", d, side))
            T.same(V.mat(new[k + 1]), W2 / den, ("contact complement", d, side))
            k += 2
    assert k == len(new)


ALL = [check_defect_pair, check_defect, check_frame, check_total, check_wedge, check_centered]
ALL31 = [check_marks, check_contacts]
