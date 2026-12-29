"""For every inequality and Gram block of the three audited files: the claimed quantity, computed directly
from the vectors (never from the coordinates of the model).  claim(V, file, line, loc, idx) -> number or matrix."""
from fractions import Fraction as Q
from functools import cache
from math import lcm

import numpy as np

from evalcoord import re


@cache
def mycap(b, c, d):
    """Exact maximum of 10/(1/x+1/y+1/(1-x-y)) over the box of possible neighbour masses, and the three small-degree bounds.
    The function 1/x+1/y+1/z is convex on the simplex, so a point satisfying the KKT conditions is the minimum."""
    h, k = d
    lo1, hi1 = max(Q(0), Q(h + 9 - b, 9)), min(Q(1), Q(h, 9))
    lo2, hi2 = max(Q(0), Q(k + 9 - c, 9)), min(Q(1), Q(k, 9))
    best = None
    cand = []
    for x in (None, lo1, hi1):
        for y in (None, lo2, hi2):
            if x is None and y is None:
                cand.append((Q(1, 3), Q(1, 3)))
            elif x is None:
                cand.append(((1 - y) / 2, y))
            elif y is None:
                cand.append((x, (1 - x) / 2))
            else:
                cand.append((x, y))
    for x, y in cand:
        z = 1 - x - y
        if min(x, y, z) <= 0 or not (lo1 <= x <= hi1 and lo2 <= y <= hi2):
            continue
        v = 10 / (1 / x + 1 / y + 1 / z)
        if best is None or v > best:
            best = v
    if best is None:
        return 0, 1
    if 1 in d:
        best = min(best, Q(2, 5))
    if 2 in d:
        best = min(best, Q(22090, 23425))
    if 3 in d:
        best = min(best, Q(710, 640))
    return best.numerator, best.denominator


def G(V, cols):
    """Real Gram matrix of a list of coefficient vectors."""
    return V.gram(np.stack(cols, 1))


def sc(cols):
    """Real Gram matrix of complex scalars."""
    c = np.array(cols, complex)
    return np.real(np.outer(c.conj(), c))


class Claims:
    def __init__(self, V):
        self.V = V
        self.t = 10 * V.p
        self.cache = {}

    def deg2(self, i, Y, Z):
        return self.V.deg(i, Y), self.V.deg(i, Z)

    def roots(self, o, d, fn):
        r = self.V.roots.get((o, d), [])
        return sum(x.w * fn(x) for x in r) if r else None

    # ------------------------------------------------------------------------------ joint_swapped
    def swap_block(self, loc, idx):
        V, o, dest, key = self.V, loc["o"], loc["dest"], loc["key"]
        k = ("sb", o, dest)
        if k not in self.cache:
            tab = {}
            for w, A, B, C, i, j in V.partner(o, dest):
                cl = V.swap_class(A, B, C, i, j, dest)
                cols = [np.sqrt(self.t[j])] + [V.swap_v(i, j, Y) for Y in ((C,) if dest else (B, C))]
                M = w * sc(cols)
                tab[cl] = tab.get(cl, 0) + M
            self.cache[k] = tab
        M = self.cache[k].get(key, None)
        ids = [0] + [1 + a for a, m in enumerate(key[1]) if m]
        if M is None:
            return np.zeros((len(ids), len(ids)))
        return M[np.ix_(ids, ids)]

    def swap_cauchy(self, loc, idx, private):
        """Cauchy slack over the common (private) neighbours of j, summed over all pairs with j of the given degrees."""
        V, o, dest = self.V, loc["o"], loc["dest"]
        a, b, c = o
        x = c if dest else b
        den = lcm(*range(1, x + 1))
        h = loc["private" if private else "common"][idx]
        k = ("sc", o, dest)
        if k not in self.cache:
            tab = {}
            for A, B, C in V.perms[o]:
                J, X = (B, C) if dest else (A, B)
                for i in A:
                    for j in J:
                        if i == j:
                            continue
                        dj = (0, V.deg(j, C)) if dest else self.deg2(j, B, C)
                        w = {z: np.sqrt(10 / V.p[j]) * V.X[j, z] for z in X if V.E[j, z]}
                        for pr in (0, 1):
                            u = np.array([v for z, v in w.items() if bool(V.E[i, z]) != bool(pr)])
                            if len(u):
                                s = (np.abs(u) ** 2).sum() - abs(u.sum()) ** 2 / len(u)
                                tab[dj, pr] = tab.get((dj, pr), 0) + s / len(V.perms[o])
            self.cache[k] = tab
        return den * self.cache[k].get((h, int(private)), 0.0)

    def twice_block(self, loc, idx):
        V, o, d = self.V, loc["o"], loc["d"]
        classes = loc["groups"].get(d, [])

        def f(r):
            cols = [r.PC @ r.n, r.PC @ r.Bf]
            for m, e in classes:
                cols.append(V.ind([j for j in r.C if not V.E[r.i, j] and min(4, V.deg(j, r.B)) == e
                                   and sum(1 for y in r.NB if V.E[y, j]) == m]))
            return 10 * G(V, cols)

        out = self.roots(o, d, f)
        return np.zeros((2 + len(classes),) * 2) if out is None else out

    def pk(self, loc):
        p = loc["p"]
        return (loc["o"], p.colours[1], bool(p.edges), p.counts)

    def path_edge_block(self, loc, idx):
        V = self.V
        return sum((w * sc([1, 10 * V.X[j, i]]) for w, A, B, C, i, j in V.pairs.get(self.pk(loc), [])), np.zeros((2, 2)))

    def capof(self, o, d):
        return mycap(o[1], o[2], d)

    def path_edge_slack(self, loc, idx):
        V, t = self.V, self.t
        n, m = self.capof(loc["o"], loc["p"].degree())
        return sum(w * t[j] * V.z2[i, j] * (n - m * t[i]) for w, A, B, C, i, j in V.pairs.get(self.pk(loc), []))

    def path_root(self, loc, idx):
        V, t, o, d = self.V, self.t, loc["o"], loc["d"]
        n, m = self.capof(o, d)

        def f(r):
            q = np.array([10 * V.X[y, r.i] for y in r.NB])
            s1 = sum(abs(q[a] - q[b]) ** 2 for a in range(len(q)) for b in range(a))
            if idx == 0:
                return s1
            Zb = sum(t[y] * V.z2[r.i, y] for y in r.NB)
            return (n - m * r.t) * (len(q) * Zb - r.t)

        return self.roots(o, d, f) or 0.0

    def path_cov(self, loc, idx):
        G0 = np.zeros((3, 3))
        for w, M in self.V.path_blocks(loc["o"], loc["label"]):
            G0 += w * M
        return G0

    def wedge_edge(self, loc, idx):
        V, t = self.V, self.t
        return sum((w * sc([1, t[i], t[j], V.z2[i, j]]) for w, A, B, C, i, j in V.pairs.get(self.pk(loc), [])), np.zeros((4, 4)))

    def wedge_edge_pos(self, loc, idx):
        V, t = self.V, self.t
        f = [lambda i, j: 10 * t[i] - 9 * t[i] ** 2, lambda i, j: 10 * t[j] - 9 * t[j] ** 2,
             lambda i, j: V.z2[i, j] - V.z2[i, j] ** 2][idx]
        return sum(w * f(i, j) for w, A, B, C, i, j in V.pairs.get(self.pk(loc), []))

    def wedge_prod(self, loc, idx):
        def f(r):
            ZB, ZC = self.V.Z(r)
            return ZB[loc["x"]] * (ZC if loc["cross"] else ZB)[loc["y"]]

        return self.roots(loc["o"], loc["d"], f) or 0.0

    def wedge_rest(self, loc, idx):
        def f(r):
            ZB, ZC = self.V.Z(r)
            return ZB[loc["x"]] * (1 - ZB.sum() - ZC.sum())

        return self.roots(loc["o"], loc["d"], f) or 0.0

    def wedge_square(self, loc, idx):
        V = self.V

        def f(r):
            z = [V.z2[r.i, j] for j in r.NB if V.endclass(V.deg(j, r.A), V.deg(j, r.C)) == loc["x"]]
            return 2 * sum(z[a] * z[b] for a in range(len(z)) for b in range(a))

        return self.roots(loc["o"], loc["d"], f) or 0.0

    def wedge_root_block(self, loc, idx):
        left, right = loc["left"], loc["right"]

        def f(r):
            ZB, ZC = self.V.Z(r)
            return sc([1, r.t] + [ZB[x] for x in left] + [ZC[y] for y in right])

        out = self.roots(loc["o"], loc["d"], f)
        return np.zeros((2 + len(left) + len(right),) * 2) if out is None else out

    def wedge_pairs(self, o, cross):
        """For all pairs of endpoints (y,w): classes, number of common centres, |u|^2 sum, |sum u|^2, projections on the common cell."""
        V = self.V
        k = ("wp", o, cross)
        if k in self.cache:
            return self.cache[k]
        out = []
        for A, B, C in V.perms[o]:
            for y in B:
                for v in C if cross else B:
                    if y == v:
                        continue
                    com = [i for i in A if V.E[i, y] and V.E[i, v]]
                    if not com:
                        continue
                    al = np.array([V.X[i, y] for i in com]) / np.sqrt(V.p[com] * V.p[y])
                    be = np.array([V.X[i, v] for i in com]) / np.sqrt(V.p[com] * V.p[v])
                    u = al.conj() * be
                    cy = V.endclass(V.deg(y, A), V.deg(y, C))
                    cv = V.endclass(V.deg(v, A), V.deg(v, B if cross else C))
                    Gm = np.array([[np.vdot(al, al), np.vdot(al, be)], [np.vdot(be, al), np.vdot(be, be)]])
                    out.append((1 / len(V.perms[o]), (cy, cv), len(com), (np.abs(u) ** 2).sum(), abs(u.sum()) ** 2,
                                Gm, V.p[y], V.p[v]))
        self.cache[k] = out
        return out

    def wedge_end(self, loc, idx):
        rows = [r for r in self.wedge_pairs(loc["o"], loc["cross"]) if r[1] == loc["key"]]
        den = loc["den"]  # positive scale: common multiple of the numbers of common neighbours in the catalogue
        assert den >= 1 and all(den % r[2] == 0 for r in rows)
        return den * sum(r[0] * (r[3] - r[4] / r[2]) for r in rows)

    def wedge_cycle(self, loc, idx):
        b = loc["o"][1]
        # sign is the table plus or minus; the order of the loop is (plus, minus) and is resolved by the caller
        s = loc["_sign"]
        tot = 0.0
        for w, key, m, su, us, Gm, py, pv in self.wedge_pairs(loc["o"], False):
            if key == loc["key"]:
                x = np.array([np.sqrt(py), s * np.sqrt(pv)])
                tot += w * 10 * (9 * re(x.conj() @ Gm @ x) * (m >= 2) - 2 * (11 - b) * (su - us))
        return tot

    # ------------------------------------------------------------------------------ joint_incidence
    def lims(self, loc):
        (a, b, c), (h, k) = loc["o"], loc["d"]
        return h, k, max(0, h + 9 - b), max(0, k + 9 - c)

    def inc(self, loc, idx, fn, size=None):
        out = self.roots(loc["o"], loc["d"], fn)
        if out is None:
            return 0.0 if size is None else np.zeros((size, size))
        return out

    def nb_gram(self, loc, idx):
        return self.inc(loc, idx, lambda r: sc([1, *(r.scal[k] for k in ("t", "M", "M1", "q", "q1"))]), 6)

    def nb_cauchy(self, loc, idx):
        def f(r):
            t, M, M1, q, q1 = (r.scal[k] for k in ("t", "M", "M1", "q", "q1"))
            return [q * M - t, q1 * M1 - t, (10 - M - M1) * (1 - q - q1) - t][idx]

        return self.inc(loc, idx, f)

    def nb_range(self, loc, idx):
        h, k, l, j = self.lims(loc)
        return self.inc(loc, idx, lambda r: (10 * h - 9 * r.scal["M"]) * (9 * r.scal["M"] - 10 * l))

    def nb_range_q(self, loc, idx):
        h, k, l, j = self.lims(loc)
        which = loc["_iter"]

        def f(r):
            x = [r.scal["q"], r.scal["q1"], 1 - r.scal["q"] - r.scal["q1"]][which]
            return x * ((10 * h - 9 * r.scal["M"]) if idx == 0 else (9 * r.scal["M"] - 10 * l))

        return self.inc(loc, idx, f)

    def nb_range2(self, loc, idx):
        h, k, l, j = self.lims(loc)
        e1, e2 = loc["sign"], loc["eps"]

        def f(r):
            x = (10 * h - 9 * r.scal["M"]) if e1 == 1 else (9 * r.scal["M"] - 10 * l)
            y = (10 * k - 9 * r.scal["M1"]) if e2 == 1 else (9 * r.scal["M1"] - 10 * j)
            return x * y

        return self.inc(loc, idx, f)

    def Hg(self, r):
        k = ("H", id(r))
        if k not in self.cache:
            V = self.V
            y = V.S(r, V.S(r, r.gi))
            self.cache[k] = V.X @ y / np.sqrt(V.p)  # component g_j^* H g_i for all j
        return self.cache[k]

    def edge_block(self, loc, idx):
        o, d, h = loc["key"]
        return 100 * self.V.edge_gram(o, d, h)

    def edge_slack(self, loc, idx):
        V = self.V
        o, d, h = loc["key"]
        tot = 0.0
        for r in V.roots.get((o, d), []):
            y = self.Hg(r)
            for j in r.NB:
                if self.deg2(j, r.A, r.C) == h:
                    tot += r.w / o[1] * 100 * (r.delta * (1 - 9 * V.p[j]) - abs(y[j]) ** 2)
        return tot

    def outer_block(self, loc, idx):
        V = self.V

        def f(r):
            N = r.NB + r.NC
            s = np.sqrt(r.p)
            cols = [r.gi - r.u - r.v, s * V.psi, r.U, r.V, r.z, r.ww]
            PN = V.proj(N)
            return 100 * G(V, [x - PN @ x for x in cols])

        return self.inc(loc, idx, f, 6)

    def nonedge_block(self, loc, idx):
        return 100 * self.V.nonedge_gram(loc["o"], loc["d"])

    def nonedge_block2(self, loc, idx):
        """The same matrix as the Gram of the vectors projected by B - R_B."""
        V = self.V

        def f(r):
            PN = V.proj(r.NB)
            cols = [r.ww, np.sqrt(r.p) * V.psi, r.U, r.V, r.z]
            return 100 * G(V, [r.PB @ x - PN @ x for x in cols])

        return self.inc(loc, idx, f, 5)

    def nonedge_slack(self, loc, idx):
        V = self.V

        def f(r):
            y = self.Hg(r)
            rest = [j for j in r.B if not V.E[r.i, j]]
            return 100 * sum(r.delta * (1 - 9 * V.p[j]) - abs(y[j]) ** 2 for j in rest)

        return self.inc(loc, idx, f)

    def offB_block(self, loc, idx):
        V = self.V
        return self.inc(loc, idx, lambda r: 100 * G(V, [x - r.PB @ x for x in (r.gi, r.v, r.U, r.V, r.z)]), 5)

    def proj_block(self, loc, idx):
        V = self.V
        names = loc["_columns"]

        def f(r):
            cols = [r.AW[:, k] for k in range(9)]
            for m1, m2 in names:
                cols.append(V.ind([j for j in r.A if j != r.i and int((V.E[r.i, r.B] & V.E[j, r.B]).sum()) == m1
                                   and int((V.E[r.i, r.C] & V.E[j, r.C]).sum()) == m2]))
            return 100 * G(V, cols)

        return self.inc(loc, idx, f, 9 + len(names))

    def J(self, x):
        return self.V.psi * self.V.ip(self.V.psi, x)

    def statefree_block(self, loc, idx):
        V = self.V
        return self.inc(loc, idx, lambda r: 100 * G(V, [r.AW[:, k] - self.J(r.W[:, k]) for k in range(9)]), 9)

    def offA_block(self, loc, idx):
        V = self.V
        return self.inc(loc, idx, lambda r: 100 * G(V, [r.W[:, k] - r.AW[:, k] for k in range(1, 9)]), 8)

    def context_block(self, loc, idx):
        V, b = self.V, loc["o"][1]

        def f(r):
            Y = [r.n, r.Bf]
            return 100 * ((b - 9) * G(V, [y - self.J(y) for y in Y]) - G(V, [V.S(r, y) for y in Y]))

        return self.inc(loc, idx, f, 2)

    def occupied_block(self, loc, idx):
        V = self.V
        aa, bb = self.capof(loc["o"], loc["d"])

        def f(r):
            D = sum(1 - 9 * V.p[j] for j in r.NB)
            Y = [r.n, r.Bf]
            M = 100 * bb * (D * G(V, Y) - G(V, [V.S(r, y) for y in Y]))
            M[1, 1] += 10 * (aa - bb * r.t) * D * r.scal["q"]
            return M

        return self.inc(loc, idx, f, 2)

    def complement_slack(self, loc, idx):
        V, b = self.V, loc["o"][1]

        def f(r):
            rest = V.ind([j for j in r.B if not V.E[r.i, j]])
            D = sum(1 - 9 * V.p[j] for j in r.B if not V.E[r.i, j])
            s = V.S(r, rest)
            return 100 * (D * re(V.ip(rest, rest)) - re(V.ip(s, s)))

        return self.inc(loc, idx, f)

    def cap_block(self, loc, idx):
        V = self.V
        aa, bb = self.capof(loc["o"], loc["d"])

        def f(r):
            Z = [r.gi, r.u, r.v, r.z, r.ww]
            if loc["outside"]:
                cols = [x - r.PA @ x for x in Z[1:]]
            else:
                cols = [r.PA @ x - self.J(x) for x in Z]
            return 10 * (aa - bb * r.t) * G(V, cols)

        return self.inc(loc, idx, f, 4 if loc["outside"] else 5)

    def sign_block(self, loc, idx):
        V, s = self.V, loc["z"]

        def f(r):
            x = r.n + s * r.m
            x = x - r.PA @ x
            y = r.U + s * r.V
            M = 100 * G(V, [x, 3 * np.sqrt(r.p) * y])
            M[1, 1] += 100 * r.delta * re(V.ip(y, y))
            return M

        return self.inc(loc, idx, f, 2)

    def frame_block(self, loc, idx):
        V = self.V

        def f(r):
            return 100 * G(V, [r.n - r.PA @ r.n, r.m - r.PA @ r.m, r.f - r.p * V.psi, V.S(r, r.f)])

        return self.inc(loc, idx, f, 4)

    def join_block(self, loc, idx):
        """Order (B,C,A) for o=(a,b,c): roots j in B, nonadjacent partners l in C, extra scalar h_jl sqrt(p_j p_l)."""
        V = self.V
        a, b, c = loc["o"]
        M = np.zeros((6, 6))
        for r in V.allroots[b, c, a]:
            for l in r.B:  # r.B is the context C of the note
                if not V.E[r.i, l]:
                    cols = V.nonedge_cols(r, l)
                    h = int((V.E[r.i, r.C] & V.E[l, r.C]).sum())
                    M += r.w * b * 100 * sc([*cols, h * np.sqrt(r.p * V.p[l])])
        return M

    # ------------------------------------------------------------------------------ tt_high_residual
    def cellvecs(self, A, B, C, i, dest):
        """N and Z for the cells of i in A. dest: context (list) of a partner in another context, or None."""
        V = self.V
        f = V.ind([i])
        N = [V.ind([y for y in Y if V.E[i, y]]) for Y in (B, C)]
        Zv = [3 * V.proj(Y) @ f for Y in (B, C)]
        N.append(V.psi - N[0] - N[1])
        Zv.append(-3 * f + Zv[0] + Zv[1])
        if dest is not None:
            k = 0 if dest is B else 1
            o = 1 - k
            N = [N[o], N[2] - N[k]]
            Zv = [Zv[o], Zv[2] - Zv[k]]
        return N, Zv

    def residual_block(self, loc, idx, complement):
        V = self.V
        o, dest, edge, n = self.pk(loc)
        k = 2 if dest else 3
        M = np.zeros((3 * k, 3 * k))
        for w, A, B, C, i, j in V.pairs.get((o, dest, edge, n), []):
            if dest:
                Ni, Zi = self.cellvecs(A, B, C, i, B)
                Nj, Zj = self.cellvecs(B, A, C, j, A)
            else:
                Ni, Zi = self.cellvecs(A, B, C, i, None)
                Nj, Zj = self.cellvecs(A, B, C, j, None)
            Ri = [x - y for x, y in zip(Ni, Zi)]
            Rj = [x - y for x, y in zip(Nj, Zj)]
            di = 1 - 9 * V.p[i]
            wt = 1 - di if complement else di
            src = Zi if complement else Ri
            m = np.zeros_like(M)
            S = np.stack(src, 1)
            T = np.stack(Rj + Zj, 1)
            if abs(wt) < 1e-12:
                m[:k, :k] = np.diag([1 / 3] * (k - 1) + [(4 - k) / 3])
            else:
                m[:k, :k] = V.gram(S) / wt
            m[:k, k:] = 10 * V.gram(S, T)
            m[k:, :k] = m[:k, k:].T
            m[k:, k:] = 100 * wt * V.gram(T)
            M += w * m
        return M

    TABLE = {
        ("joint_swapped.py", 83): lambda s, l, i: s.swap_block(l, i),
        ("joint_swapped.py", 99): lambda s, l, i: s.swap_cauchy(l, i, False),
        ("joint_swapped.py", 100): lambda s, l, i: s.swap_cauchy(l, i, True),
        ("joint_swapped.py", 132): lambda s, l, i: s.twice_block(l, i),
        ("joint_swapped.py", 172): lambda s, l, i: s.path_edge_block(l, i),
        ("joint_swapped.py", 174): lambda s, l, i: s.path_edge_slack(l, i),
        ("joint_swapped.py", 180): lambda s, l, i: s.path_root(l, i),
        ("joint_swapped.py", 206): lambda s, l, i: s.path_cov(l, i),
        ("joint_swapped.py", 259): lambda s, l, i: s.wedge_edge(l, i),
        ("joint_swapped.py", 262): lambda s, l, i: s.wedge_edge_pos(l, i),
        ("joint_swapped.py", 288): lambda s, l, i: s.wedge_prod(l, i),
        ("joint_swapped.py", 292): lambda s, l, i: s.wedge_rest(l, i),
        ("joint_swapped.py", 297): lambda s, l, i: s.wedge_square(l, i),
        ("joint_swapped.py", 313): lambda s, l, i: s.wedge_root_block(l, i),
        ("joint_swapped.py", 358): lambda s, l, i: s.wedge_end(l, i),
        ("joint_swapped.py", 363): lambda s, l, i: s.wedge_cycle(l, i),
        ("joint_incidence.py", 43): lambda s, l, i: s.nb_gram(l, i),
        ("joint_incidence.py", 53): lambda s, l, i: s.nb_cauchy(l, i),
        ("joint_incidence.py", 57): lambda s, l, i: s.nb_range(l, i),
        ("joint_incidence.py", 59): lambda s, l, i: s.nb_range_q(l, i),
        ("joint_incidence.py", 62): lambda s, l, i: s.nb_range2(l, i),
        ("joint_incidence.py", 100): lambda s, l, i: s.edge_block(l, i),
        ("joint_incidence.py", 101): lambda s, l, i: s.edge_slack(l, i),
        ("joint_incidence.py", 140): lambda s, l, i: s.outer_block(l, i),
        ("joint_incidence.py", 157): lambda s, l, i: s.nonedge_block(l, i),
        ("joint_incidence.py", 158): lambda s, l, i: s.nonedge_slack(l, i),
        ("joint_incidence.py", 169): lambda s, l, i: s.offB_block(l, i),
        ("joint_incidence.py", 219): lambda s, l, i: s.proj_block(l, i),
        ("joint_incidence.py", 220): lambda s, l, i: s.statefree_block(l, i),
        ("joint_incidence.py", 221): lambda s, l, i: s.offA_block(l, i),
        ("joint_incidence.py", 236): lambda s, l, i: s.context_block(l, i),
        ("joint_incidence.py", 242): lambda s, l, i: s.occupied_block(l, i),
        ("joint_incidence.py", 244): lambda s, l, i: s.complement_slack(l, i),
        ("joint_incidence.py", 260): lambda s, l, i: s.cap_block(l, i),
        ("joint_incidence.py", 269): lambda s, l, i: s.sign_block(l, i),
        ("joint_incidence.py", 272): lambda s, l, i: s.frame_block(l, i),
        ("joint_incidence.py", 348): lambda s, l, i: s.join_block(l, i),
        ("tt_high_residual.py", 195): lambda s, l, i: s.residual_block(l, i, False),
        ("tt_high_residual.py", 197): lambda s, l, i: s.residual_block(l, i, True),
    }
