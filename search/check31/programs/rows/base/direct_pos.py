"""Directly computed value of the quantity claimed by every nonnegative form of the area (own code).
want(d, meta) returns the number that the row has to be equal to.  d = values.Direct."""
import numpy as np
from fractions import Fraction as Q


def cellmass(d, x, k, m):
    cf = d.cf
    return cf.t[d.T.cells[x][k, m]] if (k, m) in d.T.cells[x] else np.zeros(0)


def pairkey(loc, name="p"):
    _, colours, edges, counts = loc[name]
    return colours[1], bool(edges), counts


def cap_row(num, den, t):
    return num - den*t


def want(d, meta):
    file, line, func, loc, chain, idx, up = meta
    cf, T = d.cf, d.T
    t, p, G = cf.t, cf.p, cf.G
    site = (file, line)
    if file == "model.py" and line == 91:
        return d.moment(loc["c"], loc["edges"], ())
    if file == "model.py" and line == 96:
        c, e, i, j = loc["c"], loc["edges"], loc["i"], loc["j"]
        s = -1 if idx == 0 else 1
        return d.moment(c, e, (i,)) + d.moment(c, e, (j,)) + 2*s*d.moment(c, e, (i, j))
    if site == ("unequal.py", 28):
        f2, l2, fn2, lo = up
        if fn2 == "System.exchange":
            c, e = lo["c"], lo["edges"]
            vals = [d.moment(c, e, (k,)) for k in range(len(c))]
            r = d.moment(c, e, ())
            return ("one of", [v if idx == 0 else 10*r-9*v for v in vals])
        if fn2 == "System.profile":
            sz = lo["self"][1]
            key = (sz, lo["c"][1], bool(lo["edges"]), lo["counts"])
            if l2 in (131, 132):
                w = 1 if l2 == 131 else 2
                fn = lambda *x: t[x[w]] if idx == 0 else 10-9*t[x[w]]
            elif l2 == 141:
                def fn(*x):
                    y = cellmass(d, x, lo["a"], lo["mask"])
                    assert len(y) == lo["size"]
                    return y.sum() if idx == 0 else (10-9*y).sum()
            else:
                assert l2 == 156, l2
                a = lo["a"]
                def fn(*x):
                    o, i, j = x
                    y = np.array([t[z] for z in cf.con[o[a]] if z != i and z != j and not cf.E[z, i] and not cf.E[z, j]])
                    assert len(y) == lo["left"]
                    return y.sum() if idx == 0 else (10-9*y).sum()
            return T.avg(key, fn)
        if fn2 == "Projected.split":
            return None
        raise KeyError((f2, l2, fn2))
    if site == ("model.py", 130):
        sz = loc["self"][1]
        return T.avg((sz, loc["c"][1], bool(loc["edges"]), loc["counts"]), lambda *x: 1.)
    if site == ("projections.py", 112):
        sz = loc["self"][1]
        k = loc["i"]
        return T.avg((sz, 0, False, loc["counts"]), lambda *x: 10-9*t[x[k]]-t[x[3-k]])
    if site == ("projections.py", 275):
        sz = loc["self"][1]
        dest, edge, counts = pairkey(loc)
        # norm of f_i minus its projection on the line of j
        def fn(o, i, j):
            v = cf.f[i] - cf.proj([j], cf.f[i])
            return 10*np.real(cf.cip(v, v))
        return T.avg((sz, dest, edge, counts), fn)
    if file == "unequal.py" and line in (82, 84, 88, 90):
        sz = loc["self"][1]
        dest, edge, counts = pairkey(loc)
        if line == 82:
            w = loc["i"]+1
            return T.avg((sz, dest, edge, counts), lambda *x: loc["num"]-loc["den"]*t[x[w]])
        if line == 90:
            return T.avg((sz, dest, edge, counts), lambda o, i, j: 16-9*t[i]-9*t[j])
        if line == 88:
            return T.avg((sz, dest, edge, counts), lambda o, i, j: 10-9*t[i]-9*t[j])
        w = loc["i"]+1
        k = [(10, 4, 9), (128, 125, 99)][idx]
        return T.avg((sz, dest, edge, counts), lambda *x: k[0]-k[1]*t[x[w]]-k[2]*t[x[3-w]])
    if file == "unequal.py" and line in (97, 115, 119):
        sz, dg = loc["self"][1], loc["d"]
        a, b, c = sz
        if line == 97:
            def fn(o, i):
                far = [j for j in cf.con[o[0]] if j != i and not (cf.nb[i] & cf.nb[j])]
                return 10-9*t[i]-sum(t[j] for j in far)
            return T.ravg(sz, dg, fn)
        wt = (lambda i: t[i]) if loc["weighted"] else (lambda i: 1.)
        def fn(o, i):
            if line == 115:
                n = loc["n"]
                # which target? both may have equal size: distinguish by position
                res = []
                for k in (1, 2):
                    if len(cf.con[o[k]]) == n:
                        leaves = sum(1 for j in cf.con[o[k]] if any(len(cf.N[j][q]) == 1 for q in range(3) if q != cf.ctx[j]))
                        res.append(((n-9)*25//16 - leaves)*wt(i))
                return np.array(res)
            leaves = sum(1 for j in cf.con[o[0]] if j != i and any(len(cf.N[j][q]) == 1 for q in range(3) if q != cf.ctx[j]))
            return ((a-9)*25//16 - int(1 in dg) - leaves)*wt(i)
        v = T.ravg(sz, dg, fn)
        if line == 115 and not np.isscalar(v):
            return ("one of", list(v))
        return v
    if file == "joint_covariance.py":
        o = loc["o"]
        dest, edge, counts = pairkey(loc)
        key = (o, dest, edge, counts)
        if line == 85:
            return T.avg(key, lambda q, i, j: t[i]*(loc["num"]-loc["den"]*t[i]))
        if line == 95:
            return T.avg(key, lambda q, i, j: t[i]*(10-9*t[i]-t[j]))
        if line == 97:
            return T.avg(key, lambda q, i, j: t[i]*(16-9*t[i]-9*t[j]))
        if line == 101:
            side = loc["side"]
            def fn(q, i, j):
                x = d.root[q, i]
                u = cf.P[q[side]]@cf.f[i]
                return 10*x_deg(cf, q, i, side)*10*np.real(cf.cip(u, u)) - 9*t[i]**2
            return T.avg(key, fn)
    if file == "joint_density.py":
        if line in (55, 60):
            o = loc["o"]
            dest, edge, counts = pairkey(loc)
            key = (o, dest, edge, counts)
            m, n = loc["m"], loc["n"]
            z = lambda i, j: abs(G[i, j])**2/(p[i]*p[j])
            if line == 55 and idx == 0:
                return T.avg(key, lambda q, i, j: (m-n*t[i])*z(i, j))
            if line == 55:
                return T.avg(key, lambda q, i, j: (m-n*t[i])*t[j])
            l, f = loc["l"], loc["f"]
            return T.avg(key, lambda q, i, j: (m-n*t[i])*(l-f*t[j]))
        if line == 117:
            tot = 0
            dl = 1-9*p
            A, B, C = cf.con
            for i in A:
                for j in B:
                    for k in C:
                        e = int(cf.E[i, j])+int(cf.E[j, k])+int(cf.E[i, k])
                        tot += dl[i]*dl[j]*dl[k]*(2-e)
            return 100*tot
        o, dg = loc["o"], loc["d"]
        b, c = o[1], o[2]
        if line == 80:
            def fn(q, i):
                rest = [j for j in cf.con[q[1]] if not cf.E[i, j]]
                return 100*(1-9*p[i])*sum(1-9*p[j] for j in rest)
            return T.ravg(o, dg, fn)
        m, n = loc["m"], loc["n"]
        if line == 87:
            def fn(q, i):
                x = d.root[q, i]
                rho = x["g"]-x["ub"]-x["uc"]
                if idx == 0:
                    return (m-n*t[i])*np.real(cf.cip(rho, rho))
                return t[i]*(m-n*t[i])
            return T.ravg(o, dg, fn)
        if line == 95:
            k = loc["k"]
            res = []
            for which in (0, 1, 2):
                res.append(T.ravg(o, dg, lambda q, i: 9*(m-n*t[i])*(10*k/9*sector(d, q, i, which)[0]-t[i])))
            sums = [dg[0], dg[1], min(9, b+c-9-sum(dg))]
            return ("one of", [r for r, kk in zip(res, sums) if kk == k])
    if file == "joint_middle.py" and line == 42:
        return middle(d, loc)[idx]
    if file == "joint_capacity.py" and line == 82:
        if up[1] != 106:
            return None
        lo = up[3]
        hs = cap_hs(lo)
        v = capacity(d, lo).order(hs)
        return v[loc["j"]][0][idx]
    return "missing"


def x_deg(cf, q, i, side):
    return len(cf.N[i][q[side]])


def sector(d, o, i, which):
    """q, m, and the two vectors of the three sectors of a root: |alpha|^2, 10|beta|^2"""
    cf = d.cf
    x = d.root[o, i]
    if which == 2:
        al = x["g"]-x["ub"]-x["uc"]
        be = -(cf.psi - x["lead"][:, 1]-x["lead"][:, 2])
    else:
        al = x[("ub", "uc")[which]]
        be = x["lead"][:, 1+which]
    return float(np.real(cf.cip(al, al))), 10*float(np.real(cf.cip(be, be))), al, be


def middle_list(d, o, dg, dest):
    """all (weight, k, U, vectors): i in A of degree dg, z in B adjacent, partner j in A or C adjacent to z.
    k = degree of z towards the remaining context, U = its upper bound."""
    cf, T = d.cf, d.T
    out = []
    for q, i in T.roots.get((o, dg), ()):
        A, B, C = q
        for z in cf.N[i][B]:
            for j in (cf.con[A] if dest == 0 else cf.con[C]):
                if j == i or not cf.E[j, z]:
                    continue
                if dest == 0:
                    k = len(cf.N[z][C])
                    U = len(cf.con[C]) - len(set(cf.N[i][C]) | set(cf.N[j][C]))
                else:
                    k = len(cf.N[z][A])
                    U = len(cf.con[A]) - len(cf.N[j][A])
                out.append((q, i, z, j, k, U))
    return out


def middle(d, loc):
    cf, T = d.cf, d.T
    o, dg, dest, L = loc["o"], loc["d"], loc["dest"], loc["threshold"]
    tot = np.zeros(4)
    for q, i, z, j, k, U in middle_list(d, o, dg, dest):
        assert k <= U
        if k <= L < U:
            ti, tz = cf.t[i], cf.t[z]
            e = 10*abs(cf.G[i, z])**2/cf.p[z]
            tot += [1, 10-9*ti, 10-9*tz, ti-e]
    return tot/T.norm(o)


def middle_gram(d, loc):
    cf, T = d.cf, d.T
    o, dg, dest, L = loc["o"], loc["d"], loc["dest"], loc["threshold"]
    M = np.zeros((2, 2))
    for q, i, z, j, k, U in middle_list(d, o, dg, dest):
        if k <= L < U:
            V = np.array([cf.f[z], cf.proj([z], cf.f[i])]).T
            M += cf.ip(V, V)
    return M/T.norm(o)


def capacity_triples(d, o):
    """y,z in A distinct, i in B a common neighbour: k = degree of i towards C, U = |C - N(y) u N(z)|"""
    cf = d.cf
    for q in d.orders:
        if d.T.size(q) != o:
            continue
        A, B, C = q
        for i in cf.con[B]:
            for y in cf.N[i][A]:
                for z in cf.N[i][A]:
                    if y != z:
                        U = len(cf.con[C]) - len(set(cf.N[y][C]) | set(cf.N[z][C]))
                        yield q, i, y, z, len(cf.N[i][C]), U


def capacity(d, up):
    """per degree class h of y: the four sums, and the vectors for the Gram matrix"""
    cf, T = d.cf, d.T
    o, L = up["o"], up["k"]
    acc = {}
    norm = T.norm(o)
    M = {}
    last = 0.0
    for q, i, y, z, k, U in capacity_triples(d, o):
        assert k <= U
        if k <= L < U:
            h = T.deg(q, y)
            ti, ty = cf.t[i], cf.t[y]
            gi = d.g[i]
            u = np.sqrt(10)*np.array([np.sqrt(cf.p[i]), cf.cip(gi, cf.f[y]), cf.cip(gi, cf.f[z])])
            a = acc.setdefault(h, np.zeros(4))
            a += [1, 10-9*ti, 10-9*ty, ty-abs(u[1])**2]
            M.setdefault(h, np.zeros((3, 3)))
            M[h] += np.real(np.outer(np.conj(u), u))
    return LazyRows(acc, M, norm)


def cap_hs(lo):
    k = lo["k"]
    dk, ck = lo["degree"][1], lo["cap"][1]
    return sorted({h for r, h in dk if r <= k} | {h for r, h in ck if r <= k})


class LazyRows:
    def __init__(self, acc, M, norm):
        self.acc, self.M, self.norm = acc, M, norm

    def order(self, hs):
        self.hs = hs
        return self

    def __getitem__(self, j):
        h = self.hs[j]
        return self.acc.get(h, np.zeros(4))/self.norm, self.M.get(h, np.zeros((3, 3)))/self.norm
