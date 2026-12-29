"""Values of the coordinates of the model on a configuration, from their definitions.

Written from the statements (JOINT_SPECTRAL.md table, JOINT_SWAPPED.md, JOINT_INCIDENCE.md, TT_HIGH_RESIDUAL.md),
not from the control programs.  All averages: uniform physical order with the requested sizes, uniform root i of
the first context, uniform partner j (first context without i, or second context), indicator of the recorded type.
"""
from collections import defaultdict
from functools import cached_property
from itertools import permutations

import numpy as np


def re(z):
    return float(np.real(z))


class Root:
    """Everything attached to one event i of A in one physical order (A,B,C)."""

    def __init__(self, g, A, B, C, i, w):
        self.g, self.A, self.B, self.C, self.i, self.w = g, A, B, C, i, w
        E = g.E
        self.NB = [j for j in B if E[i, j]]
        self.NC = [j for j in C if E[i, j]]
        self.d = (len(self.NB), len(self.NC))
        p = g.p[i]
        self.p, self.t, self.delta = p, 10 * p, 1 - 9 * p
        n = g.n

        def ind(s):
            v = np.zeros(n, complex)
            v[s] = 1
            return v

        PA, PB, PC = g.proj(A), g.proj(B), g.proj(C)
        self.PA, self.PB, self.PC = PA, PB, PC
        f = ind([i])
        nn, mm = ind(self.NB), ind(self.NC)
        Bf, Cf = PB @ f, PC @ f
        self.f, self.n, self.m, self.Bf, self.Cf = f, nn, mm, Bf, Cf
        # (f, n, m, Bf, Cf, Cn, Bm, CBf, BCf)
        self.W = np.stack([f, nn, mm, Bf, Cf, PC @ nn, PB @ mm, PC @ Bf, PB @ Cf], 1)
        self.AW = PA @ self.W
        s = np.sqrt(p)
        self.u, self.v = Bf / s, Cf / s
        self.z, self.ww = PC @ self.u, PB @ self.v
        self.U, self.V = self.u - PA @ self.u, self.v - PA @ self.v
        self.gi = f / s

    def ip(self, x, y):
        return np.vdot(x, self.g.X @ y)

    def q(self):
        return re(self.ip(self.u, self.u))

    def q1(self):
        return re(self.ip(self.v, self.v))

    @cached_property
    def scal(self):
        g = self.g
        M = 10 * g.p[self.NB].sum()
        M1 = 10 * g.p[self.NC].sum()
        return dict(t=self.t, M=M, M1=M1, q=self.q(), q1=self.q1())


class Values:
    def __init__(self, cfg):
        self.c = cfg
        self.X, self.E, self.p, self.n = cfg.X, cfg.E, cfg.p, cfg.n
        self._proj = {}
        self.perms = defaultdict(list)
        for A, B, C in cfg.orders():
            self.perms[len(A), len(B), len(C)].append((A, B, C))
        self.roots = defaultdict(list)
        self.allroots = defaultdict(list)
        for o, ps in self.perms.items():
            for A, B, C in ps:
                for i in A:
                    r = Root(self, A, B, C, i, 1 / (len(ps) * len(A)))
                    self.roots[o, r.d].append(r)
                    self.allroots[o].append(r)
        self.psi = np.zeros(self.n, complex)
        self.psi[cfg.ctx[0]] = 1
        self.z2 = np.abs(self.X) ** 2 / np.outer(self.p, self.p)
        self.pairs = defaultdict(list)
        E = self.E
        for o, ps in self.perms.items():
            for A, B, C in ps:
                for i in A:
                    for dest, J in enumerate((A, B)):
                        w = 1 / (len(ps) * len(A) * (len(J) - (dest == 0)))
                        for j in J:
                            if i == j:
                                continue
                            counts = []
                            for Y in (A, B, C):
                                x = E[i][Y].copy()
                                y = E[j][Y].copy()
                                for k, e in enumerate(Y):
                                    if e in (i, j):
                                        x[k] = y[k] = False
                                counts.append((int((x & ~y).sum()), int((y & ~x).sum()), int((x & y).sum())))
                            self.pairs[o, dest, bool(E[i, j]), tuple(counts)].append((w, A, B, C, i, j))

    def proj(self, Y):
        k = tuple(Y)
        if k not in self._proj:
            d = np.zeros(self.n)
            d[list(Y)] = 1 / self.p[list(Y)]
            self._proj[k] = d[:, None] * self.X
        return self._proj[k]

    def ip(self, x, y):
        return np.vdot(x, self.X @ y)

    def gram(self, V, W=None):
        W = V if W is None else W
        return np.real(V.conj().T @ self.X @ W)

    def ind(self, s):
        v = np.zeros(self.n, complex)
        v[list(s)] = 1
        return v

    def deg(self, i, Y):
        return int(self.E[i][list(Y)].sum())

    def records(self):
        return set(self.pairs)

    def cells(self, A, B, C, i, j):
        out = {}
        for a, Y in enumerate((A, B, C)):
            for mask in (1, 2, 3):
                out[a, mask] = [y for y in Y if y not in (i, j) and int(self.E[i, y]) + 2 * int(self.E[j, y]) == mask]
        return out

    # ----- coordinates -------------------------------------------------------------------------------------
    def assign(self, bank):
        val = {0: 1.0}
        self.maxdev = 0.0

        def put(form, x, tag):
            form = {i: c for i, c in form.items() if c}
            if len(form) == 1:
                ((i, c),) = form.items()
                if i not in val:
                    if c == 1:
                        val[i] = x
                        return
                    raise ValueError((tag, form))
                got = c * val[i]
            else:
                got = sum(c * val[i] for i, c in form.items())
            assert abs(got - x) < 1e-9 * (1 + abs(x)), (tag, got, x)
            self.maxdev = max(self.maxdev, abs(got - x))

        # base pair Grams: ten times the Gram matrix of psi, f_i, f_j, cell sums, projections on cells
        for o, view in bank.views.items():
            for (c, edges, n), p in view.pairs.items():
                facts = self.pairs.get((o, c[1], bool(edges), n), [])
                k = len(p.g)
                G = np.zeros((k, k))
                r = e = 0.0
                req = {v: u for u, v in p.projections.items()}
                for w, A, B, C, i, j in facts:
                    cell = self.cells(A, B, C, i, j)
                    V = [self.psi, self.ind([i]), self.ind([j])] + [self.ind(cell[t]) for t in p.cells]
                    for h in range(len(V), k):
                        side, a, mask = req[h]
                        T = cell[a, mask]
                        x = np.zeros(self.n, complex)
                        x[T] = self.X[T, (i, j)[side]] / self.p[T]
                        V.append(x)
                    V = np.stack(V, 1)
                    G += w * 10 * self.gram(V)
                    r += w
                    e += w * 10 * abs(self.X[j, i]) ** 2 / self.p[j]
                put(p.r, r, "r")
                for a in range(k):
                    for b in range(k):
                        put(p.g[a][b], G[a, b], ("g", o, n, a, b))
                if edges:
                    put(view.energy[p.counts], e, "energy")
        rootsum = self.rootsum
        for name, i in bank.ids.items():
            if i in val:
                continue
            x = self.named(name, rootsum)
            if x is None:
                continue
            val[i] = x
        self.val = val
        return val

    def rootsum(self, o, d, fn):
        return sum(r.w * fn(r) for r in self.roots.get((o, d), []))

    def pairsum(self, key, fn):
        return sum(w * fn(A, B, C, i, j) for w, A, B, C, i, j in self.pairs.get(key, []))

    def named(self, name, rootsum):
        t = 10 * self.p
        z2 = self.z2
        kind = name[0]
        if kind == "moment":
            return None
        if isinstance(kind, tuple):
            o = name[0]
            if name[1] == "twice":
                _, _, d, (i, j) = name
                if j <= 4:
                    return rootsum(o, d, lambda r: 10 * re(r.ip(r.W[:, i], r.W[:, j + 4])))
                return rootsum(o, d, lambda r: 10 * re(r.ip(r.W[:, i], r.W[:, j])))
            if name[1] == "energy":
                raise ValueError(name)
            return None  # through ...: not needed, checked by the caller
        if kind == "joint":
            if name[1] == "half_second":
                o, d = name[2]
                return rootsum(o, d, lambda r: r.t**2 / 2)
            key = name[2]
            if name[1] == "square":
                return self.pairsum(key, lambda A, B, C, i, j: z2[i, j])
            if name[1] == "half_product":
                return self.pairsum(key, lambda A, B, C, i, j: t[i] * t[j] / 2)
            return None
        if kind == "spectral":
            if name[1] == "pair":
                _, _, what, dest, o, n, side = name
                key = (o, dest, False, n)

                def H(Y, i, j):  # <g_j, Y g_i>
                    return self.X[j, Y] @ (self.X[Y, i] / self.p[Y]) / np.sqrt(self.p[i] * self.p[j])

                if what == "product":
                    return self.pairsum(key, lambda A, B, C, i, j: t[i] * t[j] / 2)
                if what == "norm":
                    return self.pairsum(key, lambda A, B, C, i, j: abs(H(C if dest or side else B, i, j)) ** 2)
                if what == "mix":
                    return self.pairsum(key, lambda A, B, C, i, j: re(np.conj(H(B, i, j)) * H(C, i, j)))
                return None
            if name[1] == "root":
                _, _, what, o, d = name
                return self.root_value(what, o, d)
            if name[1] == "word":
                _, _, o, d, u = name

                def word(r):
                    x = r.gi
                    for c in reversed(u):
                        x = {"a": r.PA, "b": r.PB, "c": r.PC}[c] @ x
                    return re(r.ip(r.gi, x))

                return rootsum(o, d, word)
        if kind == "swap":
            _, o, dest, key, what = name
            h, counts, d = key
            total = 0.0
            for w, A, B, C, i, j in self.partner(o, dest):
                if self.swap_class(A, B, C, i, j, dest) != key:
                    continue
                vb = self.swap_v(i, j, C if dest else B)
                if what == "norm":
                    total += w * abs(vb) ** 2
                else:
                    total += w * re(np.conj(vb) * self.swap_v(i, j, C))
            return total
        if kind == "path_edge":
            return self.pairsum(name[1], lambda A, B, C, i, j: 100 * abs(self.X[i, j]) ** 2)
        if kind == "path_cov":
            _, o, label, k = name
            tot = 0.0
            for w, G in self.path_blocks(o, label):
                tot += w * [G[1, 1], G[1, 2], G[2, 2]][k]
            return tot / (2 * o[0])
        if kind in ("wedge_same", "wedge_cross"):
            _, o, d, x, y = name

            def f(r):
                ZB, ZC = self.Z(r)
                return ZB[x] * (ZC if kind == "wedge_cross" else ZB)[y]

            return rootsum(o, d, f)
        if kind == "wedge_fourth":
            return self.pairsum(name[1], lambda A, B, C, i, j: z2[i, j] ** 2)
        if kind == "wedge_second":
            _, o, d, e = name
            tot = 0.0
            for r in self.roots.get((o, d), []):
                for j in r.NB:
                    if (self.deg(j, r.A), self.deg(j, r.C)) == e:
                        tot += r.w / o[1] * r.t**2
            return tot
        if kind == "inc_edge":
            _, o, d, h, i, j = name
            return self.edge_gram(o, d, h)[i, j]
        if kind == "inc_nonedge":
            _, o, d, i, k = name
            return self.nonedge_gram(o, d)[i, k]
        if kind == "inc_A":
            _, o, d, i, j = name
            return rootsum(o, d, lambda r: re(r.ip(r.AW[:, i], r.AW[:, j])))
        if kind == "tt_rescale":
            _, o, dest, edge, n, side, label = name

            def f(A, B, C, i, j):
                Y = (A, B, C)[side]
                k = i if label.startswith("source") else j
                N = self.ind([y for y in Y if self.E[k, y]])
                Zv = 3 * self.proj(Y) @ self.ind([k])
                di = 1 - 9 * self.p[i]
                if label == "source_r":
                    if abs(di) < 1e-12:
                        assert np.allclose(self.gram(np.stack([N - Zv], 1)), 0, atol=1e-10)
                        return 1 / 3
                    return re(self.ip(N - Zv, N - Zv)) / di
                if label == "source_z":
                    return re(self.ip(Zv, Zv)) / (1 - di)
                return di * re(self.ip(N, N) if label == "target_n" else self.ip(Zv, Zv))

            return self.pairsum((o, dest, edge, n), f)
        return None

    def partner(self, o, dest):
        for A, B, C in self.perms[o]:
            J = B if dest else A
            w = 1 / (len(self.perms[o]) * len(A) * (len(J) - (not dest)))
            for i in A:
                for j in J:
                    if j != i:
                        yield w, A, B, C, i, j

    def swap_v(self, i, j, Y):
        """sqrt(10) g_j^* S_Y(i)."""
        N = [y for y in Y if self.E[i, y]]
        return np.sqrt(10 / self.p[j]) * self.X[j, N].sum()

    def swap_class(self, A, B, C, i, j, dest):
        clip = lambda k: 4 if k >= 4 else 3
        mB = sum(1 for y in B if self.E[i, y] and self.E[j, y])
        mC = sum(1 for y in C if self.E[i, y] and self.E[j, y])
        d = (clip(self.deg(i, B)), clip(self.deg(i, C)))
        if dest:
            return ((0, self.deg(j, C)), (mC,), d)
        return ((self.deg(j, B), self.deg(j, C)), (mB, mC), d)

    def path_blocks(self, o, label):
        """All paths y - i - w with i in A, y in B, w in C; weights for the average over the pairs (y,w)."""
        a, b, c = o
        cut = lambda *d: tuple(min(4, x) for x in d)
        for A, B, C in self.perms[o]:
            wt = 1 / (len(self.perms[o]) * b * c)
            for y in B:
                for v in C:
                    com = [i for i in A if self.E[i, y] and self.E[i, v]]
                    if not com:
                        continue
                    l1 = cut(self.deg(y, C), self.deg(y, A))
                    l2 = cut(self.deg(v, B), self.deg(v, A))
                    lab = (*sorted((l1, l2)), len(com)) if b == c else (l1, l2, len(com))
                    if label is not None and lab != label:
                        continue
                    for i in com:
                        s = 10 * (self.X[y, i] + self.X[v, i])
                        cols = np.array([1, s, 10 * self.p[i]])
                        yield wt, np.real(np.outer(cols.conj(), cols))

    @staticmethod
    def endclass(c, o):
        """c = degree towards the context of the centre, o = degree towards the third context."""
        if c <= 2:
            return 0
        if o <= 2:
            return 1
        if (c, o) == (3, 3):
            return 2
        return 3 if c == 3 else 4

    def Z(self, r):
        ZB, ZC = np.zeros(5), np.zeros(5)
        for j in r.NB:
            ZB[self.endclass(self.deg(j, r.A), self.deg(j, r.C))] += self.z2[r.i, j]
        for j in r.NC:
            ZC[self.endclass(self.deg(j, r.A), self.deg(j, r.B))] += self.z2[r.i, j]
        return ZB, ZC

    def edge_cols(self, r, j):
        """(g_j^* g, sqrt(p_i p_j), U_j, V_j, z_j)"""
        s = np.sqrt(self.p[j])
        row = self.X[j]
        return np.array([row @ r.gi / s, np.sqrt(r.p * self.p[j]), row @ r.U / s, row @ r.V / s, row @ r.z / s])

    def nonedge_cols(self, r, j):
        s = np.sqrt(self.p[j])
        row = self.X[j]
        return np.array([row @ r.ww / s, np.sqrt(r.p * self.p[j]), row @ r.U / s, row @ r.V / s, row @ r.z / s])

    def edge_gram(self, o, d, h):
        k = ("eg", o, d, h)
        if k not in self._proj:
            G = np.zeros((5, 5))
            for r in self.roots.get((o, d), []):
                for j in r.NB:
                    if (self.deg(j, r.A), self.deg(j, r.C)) == h:
                        c = self.edge_cols(r, j)
                        G += r.w / o[1] * np.real(np.outer(c.conj(), c))
            self._proj[k] = G
        return self._proj[k]

    def nonedge_gram(self, o, d):
        k = ("ng", o, d)
        if k not in self._proj:
            G = np.zeros((5, 5))
            for r in self.roots.get((o, d), []):
                for j in r.B:
                    if not self.E[r.i, j]:
                        c = self.nonedge_cols(r, j)
                        G += r.w * np.real(np.outer(c.conj(), c))
            self._proj[k] = G
        return self._proj[k]

    SCALE = {"r": 1, "t": 2, "q": 1, "w": 2, "m": 16, "y": 16, "K": 1, "U": 1, "C": 1, "diag": 1, "diag_mix": 1,
             "X": 1, "k": 4, "B": 16, "qm": 16, "qm_other": 16, "mass2": 128, "mass_mix": 128}

    def S(self, r, x):
        """(2(A+B+C) - 3 - 3 psi psi^*) x"""
        return 2 * (r.PA @ x + r.PB @ x + r.PC @ x) - 3 * x - 3 * self.psi * self.ip(self.psi, x)

    def root_value(self, what, o, d):
        def f(r):
            s = r.scal
            t, M, M1, q, q1 = s["t"], s["M"], s["M1"], s["q"], s["q1"]
            if what == "K":
                return re(self.ip(r.PA @ r.u, r.PA @ r.u))
            if what == "U":
                return re(self.ip(r.PA @ r.u, r.PA @ r.v))
            if what == "C":
                return re(self.ip(r.z, r.z))
            if what == "X":
                return re(self.ip(r.z, r.ww))
            if what in ("k", "B"):
                Tg = self.S(r, self.S(r, r.gi))
                if what == "k":
                    return re(self.ip(Tg, r.PA @ r.u)) - r.delta * q
                return re(self.ip(r.PA @ Tg, r.PA @ Tg)) - r.delta**2
            return {"r": 1, "t": t, "q": q, "w": t * q, "m": M, "y": t * M, "diag": q * q, "diag_mix": q * q1,
                    "qm": q * M, "qm_other": q * M1, "mass2": M * M, "mass_mix": M * M1}[what]

        return self.rootsum(o, d, f) / self.SCALE[what]
