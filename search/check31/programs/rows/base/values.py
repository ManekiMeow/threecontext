"""Value of every coordinate that occurs in the rows of the area 'base', from its definition.
Own code; only the NAMES of the coordinates are read from the author's model."""
from collections import defaultdict
from itertools import product, combinations
import numpy as np
from engine import Conf, Tables, orders

SCALE = dict(r=1, t=2, q=1, w=2, m=16, y=16, K=1, U=1, C=1, diag=1, diag_mix=1, X=1, k=4, B=16,
             qm=16, qm_other=16, mass2=128, mass_mix=128)


class Direct:
    def __init__(self, cf, base=(0, 1, 2)):
        self.cf = cf
        self.T = Tables(cf)
        self.base = cf.sizes
        n = cf.n
        self.aut = [o for o in orders() if self.T.size(o) == self.base]
        self.orders = orders()
        self.root = {}
        G = cf.G
        P = cf.P
        self.g = [cf.f[i]/np.sqrt(cf.p[i]) for i in range(n)]
        for (sz, d), lst in self.T.roots.items():
            for o, i in lst:
                self.root[o, i] = self.root_data(o, i)
        self.mom = {}
        self.H = None

    # ---------- one root
    def root_data(self, o, i):
        cf = self.cf
        PA, PB, PC = (cf.P[k] for k in o)
        g = self.g[i]
        f = cf.f[i]
        ub, uc = PB@g, PC@g
        SB, SC = cf.sumf(cf.N[i][o[1]]), cf.sumf(cf.N[i][o[2]])
        UB, UC = PB@f, PC@f
        lead = [f, SB, SC, UB, UC, PC@SB, PB@SC, PC@UB, PB@UC]
        re = lambda u, v: float(np.real(cf.cip(u, v)))
        t = cf.t[i]
        qb, qc = re(ub, ub), re(uc, uc)
        mb, mc = 10*re(SB, SB), 10*re(SC, SC)
        au, av = PA@ub, PA@uc
        d = dict(r=1., t=t, second=t*t, q=qb, w=t*qb, m=mb, y=t*mb, K=re(au, au), U=re(au, av),
                 C=re(PC@ub, PC@ub), diag=qb*qb, diag_mix=qb*qc, X=re(g, PB@PC@PB@PC@g),
                 qm=qb*mb, qm_other=qb*mc, mass2=mb*mb, mass_mix=mb*mc)
        d["lead"] = np.array(lead).T
        d["g"], d["ub"], d["uc"] = g, ub, uc
        d["P"] = (PA, PB, PC)
        return d

    def rootavg(self, name, sz, d):
        return self.T.ravg(sz, d, lambda o, i: self.root[o, i][name])

    def word(self, sz, d, u):
        def fn(o, i):
            x = self.root[o, i]
            v = x["g"]
            for c in reversed(u):
                v = x["P"]["abc".index(c)]@v
            return float(np.real(self.cf.cip(x["g"], v)))
        return self.T.ravg(sz, d, fn)

    def twice(self, sz, d, i, j):
        """same-side names (<5) mean the two vectors projected to the opposite context"""
        if j < 5:
            i, j = i+4, j+4
        def fn(o, r):
            L = self.root[o, r]["lead"]
            return 10*float(np.real(self.cf.cip(L[:, i], L[:, j])))
        return self.T.ravg(sz, d, fn)

    # ---------- incidence columns of a cross pair (i in A, j in B)
    def columns(self, o, i, j):
        """y, r, U, V, z, w of the notes"""
        cf = self.cf
        x = self.root[o, i]
        PA, PB, PC = x["P"]
        g, h = x["g"], self.g[j]
        y = cf.cip(h, g)
        w = cf.cip(h, x["uc"])
        U = y - cf.cip(h, PA@x["ub"])
        V = w - cf.cip(h, PA@x["uc"])
        z = cf.cip(h, PC@x["ub"])
        r = np.sqrt(cf.p[i]*cf.p[j])
        return dict(y=y, r=r, U=U, V=V, z=z, w=w)

    def inc_edge(self, sz, d, h, a, b):
        names = "yrUVz"
        key = ("inc", sz, d, h)
        if key not in self.mom:
            M = np.zeros((5, 5))
            for (s2, dest, edge, counts), lst in self.T.pairs.items():
                if s2 != sz or not edge:
                    continue
                for o, i, j in lst:
                    if self.T.deg(o, i) == d and self.degj(o, j) == h:
                        c = self.columns(o, i, j)
                        v = np.array([c[k] for k in names])
                        M += np.real(np.outer(np.conj(v), v))
            self.mom[key] = M/self.T.norm(sz, 1)
        return self.mom[key][a, b]

    def inc_nonedge(self, sz, d, a, b):
        names = "wrUVz"
        key = ("non", sz, d)
        if key not in self.mom:
            M = np.zeros((5, 5))
            for o, i in self.T.roots.get((sz, d), ()):
                for j in self.cf.con[o[1]]:
                    if not self.cf.E[i, j]:
                        c = self.columns(o, i, j)
                        v = np.array([c[k] for k in names])
                        M += np.real(np.outer(np.conj(v), v))
            self.mom[key] = M/self.T.norm(sz)
        return self.mom[key][a, b]

    def degj(self, o, j):
        """degrees of the partner j in context o[1]: towards o[0] and o[2]"""
        cf = self.cf
        return tuple(len(cf.N[j][k]) for k in o if k != cf.ctx[j])

    # ---------- population vectors
    def quotient(self, sz, d, h, k):
        """products k=0: (B W_A, A W_B), 1: (C W_A, A W_B), 2: (B W_A, C W_B), averaged over the orders"""
        cf = self.cf
        tot = 0
        for o in orders():
            if self.T.size(o) != sz:
                continue
            A, B, C = o
            WA = self.W(o, 0, d)
            WB = self.W(o, 1, h)
            l, r = ((B, A), (C, A), (B, C))[k]
            tot += float(np.real(cf.cip(cf.P[l]@WA, cf.P[r]@WB)))
        return tot/self.T.count[sz]

    def W(self, o, side, d):
        cf = self.cf
        v = np.zeros(cf.n+1, complex)
        for i in cf.con[o[side]]:
            deg = self.T.deg(o, i) if side == 0 else self.degj(o, i)
            if deg == d:
                v = v + cf.f[i] - cf.p[i]*cf.psi
        return 10*v

    # ---------- labelled moments
    def moment(self, c, edges, mark):
        key = ("mom", c)
        if key not in self.mom:
            cf = self.cf
            n = len(c)
            prs = list(combinations(range(n), 2))
            acc = defaultdict(float)
            tot = 0
            for o in self.aut:
                grids = np.meshgrid(*[np.array(cf.con[o[k]]) for k in c], indexing="ij") if n else []
                X = [g.ravel() for g in grids]
                ok = np.ones(X[0].size if n else 1, bool)
                for a, b in prs:
                    ok &= X[a] != X[b]
                X = [x[ok] for x in X]
                size = int(ok.sum())
                tot += size
                code = np.zeros(size, int)
                for q, (a, b) in enumerate(prs):
                    code |= cf.E[X[a], X[b]].astype(int) << q
                for cd in np.unique(code):
                    sel = code == cd
                    e = tuple(pr for q, pr in enumerate(prs) if cd >> q & 1)
                    acc[e, ()] += sel.sum()
                    for a in range(n):
                        acc[e, (a,)] += cf.t[X[a][sel]].sum()
                    for a, b in e:
                        acc[e, (a, b)] += 10*np.real(cf.G[X[a][sel], X[b][sel]]).sum()
            self.mom[key] = {k: v/tot for k, v in acc.items()}
        return self.mom[key].get((edges, mark), 0.0)

    # ---------- dispatch on the name
    def value(self, nm):
        T, cf = self.T, self.cf
        if nm[0] == "moment":
            return self.moment(*nm[1:])
        if isinstance(nm[0], tuple):
            sz = nm[0]
            if isinstance(nm[1], tuple):
                (c, edges, counts), rest = nm[1], nm[2:]
                key = (sz, c[1], bool(edges), counts)
                if rest == ("r",):
                    return T.avg(key, lambda *x: 1.)
                lab, M = T.gram(key)
                if rest == ("x",):
                    return M[1, 2]
                if len(rest) == 1:
                    return M[rest[0]+1, rest[0]+1]
                if rest[0] == "norm":
                    _, r, j = rest
                    k = lab.index(("p", r, *lab[j][1:]))
                    return M[k, k]
                if rest[0] == "cross":
                    a = rest[1]
                    return M[lab.index(("p", 0, a, 3)), lab.index(("p", 1, a, 3))]
                if rest[0] == "entry":
                    return M[rest[1], rest[2]]
                return M[rest[0], rest[1]]
            if nm[1] == "energy":
                a, b, c = nm[2]
                key = (sz, 1, True, nm[2])
                return T.avg(key, lambda o, i, j: 10*abs(cf.G[i, j])**2/cf.p[j])
            if nm[1] == "twice":
                return self.twice(sz, nm[2], *nm[3])
            return np.nan
        if nm[0] == "joint":
            if nm[1] == "half_second":
                (sz, d) = nm[2]
                return self.rootavg("second", sz, d)/2
            key = nm[2]
            if nm[1] == "square":
                return T.avg(key, lambda o, i, j: abs(cf.G[i, j])**2/(cf.p[i]*cf.p[j]))
            return T.avg(key, lambda o, i, j: cf.t[i]*cf.t[j]/2)
        if nm[0] == "spectral":
            if nm[1] == "root":
                name, sz, d = nm[2:]
                if name in ("k", "B"):
                    return np.nan
                return self.rootavg(name, sz, d)/SCALE[name]
            if nm[1] == "word":
                return self.word(*nm[2:])
            if nm[1] == "pair" and nm[2] == "product":
                _, _, _, dest, sz, counts, side = nm
                return T.avg((sz, dest, False, counts), lambda o, i, j: cf.t[i]*cf.t[j]/2)
            return np.nan
        if nm[0] == "pair_t2":
            _, dest, sz, counts = nm
            return T.avg((sz, dest, False, counts), lambda o, i, j: cf.t[i]**2)
        if nm[0] == "wedge_second":
            _, sz, d, h = nm
            tot = 0
            for (s2, dest, edge, counts), lst in T.pairs.items():
                if s2 == sz and edge:
                    for o, i, j in lst:
                        if T.deg(o, i) == d and self.degj(o, j) == h:
                            tot += cf.t[i]**2
            return tot/T.norm(sz, 1)
        if nm[0] == "inc_edge":
            return self.inc_edge(*nm[1:])
        if nm[0] == "inc_nonedge":
            return self.inc_nonedge(*nm[1:])
        if nm[0] == "quotient":
            return self.quotient(*nm[2:])/25
        return np.nan

    def vector(self, ids):
        x = np.full(len(ids), np.nan)
        for nm, i in ids.items():
            x[i] = self.value(nm)
        return x


def ev(form, x):
    return sum(c*x[i] for i, c in form.items() if c)


def mag(form, x):
    return sum(abs(c*x[i]) for i, c in form.items() if c)
