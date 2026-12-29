"""Directly computed Gram matrix for every positive semidefinite block of the area (own code).
Every matrix is an average of real parts of products of explicitly given vectors (or scalars)."""
import numpy as np
from collections import defaultdict
from direct_pos import sector, pairkey, middle_gram, capacity, cap_hs


def re(M):
    return np.real(M)


def gramv(cf, V):
    """Re of the products of the columns (no factor)"""
    return np.real(np.conj(V).T @ cf.G @ V)


def pair_deg(d, o, j):
    cf = d.cf
    return tuple(len(cf.N[j][k]) for k in o if k != cf.ctx[j])


def common(cf, i, j, k):
    return sum(1 for z in cf.con[k] if cf.E[i, z] and cf.E[j, z])


def want(d, meta, block):
    file, line, func, loc, chain, idx, up = meta
    cf, T = d.cf, d.T
    t, p, G = cf.t, cf.p, cf.G
    if file == "model.py" and line == 160:
        key = (loc["self"][1], loc["c"][1], bool(loc["edges"]), loc["counts"])
        return T.gram(key)[1]
    if file == "projections.py" and line == 274:
        sz = loc["self"][1]
        dest, edge, counts = pairkey(loc)
        def fn(o, i, j):
            V = np.array([cf.f[j], cf.proj([j], cf.f[i])]).T
            return cf.ip(V, V)
        return mean(T, (sz, dest, edge, counts), fn, 2)
    if file == "twice.py" and line in (99, 101):
        sz, dg = loc["s"][1], loc["d"]
        if line == 99:
            keys = loc["output"][1]
            def fn(o, i):
                L = d.root[o, i]["lead"]
                cols = [L[:, k] for k in range(9)]
                for g in keys:
                    if g == "i":
                        cols.append(cf.f[i])
                    else:
                        cols.append(cf.sumf([j for j in cf.con[o[0]] if j != i and
                                             (common(cf, i, j, o[1]), common(cf, i, j, o[2])) == g]))
                V = np.array(cols).T
                return cf.ip(V, V)
            return rmean(T, sz, dg, fn, 9+len(keys))
        labels = loc["labels"]
        a = labels[1]
        keys = loc["data"][1]
        def fn(o, i):
            L = d.root[o, i]["lead"]
            cols = [L[:, k] for k in labels]
            X, Y = o[a], o[3-a]
            for edge, m in keys:
                cols.append(cf.sumf([j for j in cf.con[X] if bool(cf.E[i, j]) == edge and common(cf, i, j, Y) == m]))
            V = np.array(cols).T
            return cf.ip(V, V)
        return rmean(T, sz, dg, fn, len(labels)+len(keys))
    if file == "unequal.py" and line == 133:
        sz, dg, dest = loc["self"][1], loc["d"], loc["dest"]
        keys = loc["cols"][1]
        def fn(o, i):
            L = d.root[o, i]["lead"]
            cols = [L[:, k] for k in range(5)]
            for edges, cm in keys:
                S = []
                for j in cf.con[o[dest]]:
                    if j == i or bool(cf.E[i, j]) != bool(edges):
                        continue
                    if tuple(common(cf, i, j, o[k]) for k in range(3)) == cm:
                        S.append(j)
                cols.append(cf.sumf(S))
            # the root itself also belongs to the context for dest=0 but is no column
            V = np.array(cols).T
            return cf.ip(V, V)
        return rmean(T, sz, dg, fn, 5+len(keys))
    if file == "joint_refine.py" and line == 68:
        sz, dg, dest = loc["o"], loc["d"], loc["dest"]
        keys = loc["columns"][1]
        assert loc["mode"] == "full"
        labels = list(range(9)) if dest == 0 else [0, dest, 3-dest, dest+2, 5-dest, dest+4, 7-dest, 9-dest]
        def fn(o, i):
            L = d.root[o, i]["lead"]
            cols = [L[:, k] for k in labels]
            for g in keys:
                S = []
                for j in cf.con[o[dest]]:
                    if j == i:
                        continue
                    if dest == 0:
                        lab = ((common(cf, i, j, o[1]), common(cf, i, j, o[2])), pair_deg(d, o, j))
                    else:
                        Y = o[3-dest]
                        # degrees of j towards the root context and the remaining one
                        lab = (bool(cf.E[i, j]), common(cf, i, j, Y),
                               (len(cf.N[j][o[0]]), len(cf.N[j][Y])))
                    if lab == g:
                        S.append(j)
                cols.append(cf.sumf(S))
            V = np.array(cols).T
            return cf.ip(V, V)
        return rmean(T, sz, dg, fn, len(labels)+len(keys))
    if file == "joint_covariance.py" and line in (71,):
        sz, dg, dest = loc["o"], loc["d"], loc["dest"]
        keys = loc["columns"][1]
        def fn(o, i):
            M = np.zeros((4+len(keys),)*2)
            x = d.root[o, i]
            mb, mc = [10*sum(p[z] for z in cf.N[i][o[k]]) for k in (1, 2)]
            for j in cf.con[o[dest]]:
                if j == i:
                    continue
                lab = (bool(cf.E[i, j]), pair_deg(d, o, j),
                       tuple(min(2, common(cf, i, j, o[k])) for k in (1, 2)))
                v = np.array([t[i], mb, mc, t[j]] + [1.0*(lab == g) for g in keys])
                M += np.outer(v, v)
            return M
        return rmean(T, sz, dg, fn, 4+len(keys))
    if file == "joint_covariance.py" and line == 92:
        dest, edge, counts = pairkey(loc)
        return mean(T, (loc["o"], dest, edge, counts), lambda o, i, j: np.outer([1, t[i], t[j]], [1, t[i], t[j]]), 3)
    if file == "joint_density.py":
        if line == 61:
            dest, edge, counts = pairkey(loc)
            def fn(o, i, j):
                v = np.array([cf.cip(d.g[i], d.g[j]), np.sqrt(t[i]*t[j])])
                return re(np.outer(np.conj(v), v))
            return mean(T, (loc["o"], dest, edge, counts), fn, 2)
        o, dg = loc["o"], loc["d"]
        if line == 88:
            def fn(q, i):
                _, _, al, be = sector(d, q, i, 2)
                V = np.array([al, np.sqrt(10*t[i])*be]).T
                return gramv(cf, V)
            return rmean(T, o, dg, fn, 2)
        if line == 96:
            k = loc["k"]
            b, c = o[1], o[2]
            ks = [dg[0], dg[1], min(9, b+c-9-sum(dg))]
            # position of this sector in the list of the loop
            res = []
            for which in range(3):
                if ks[which] != k:
                    continue
                def fn(q, i):
                    x, m, al, be = sector(d, q, i, which)
                    ti = t[i]
                    L = 10*k/9
                    V = np.array([np.sqrt(ti)*al, np.sqrt(10)*be]).T
                    A = np.zeros((4, 4))
                    A[:2, :2] = (L-m)*gramv(cf, V)
                    v = np.array([0, m, ti, 1])
                    A += np.outer(v, v)
                    A[0, 0] += ti*(m*x-ti)
                    return 9*A
                res.append(rmean(T, o, dg, fn, 4))
            return ("one of", res)
        if line == 104:
            def fn(q, i):
                x = d.root[q, i]
                V = np.array([t[i]*x["g"], x["ub"], x["uc"], x["g"]-x["ub"]-x["uc"]]).T
                return gramv(cf, V)
            return rmean(T, o, dg, fn, 4)
    if file == "joint_middle.py" and line == 43:
        return middle_gram(d, loc)
    if file == "joint_capacity.py" and line == 84:
        if up[1] != 106:
            return None
        lo = up[3]
        hs = cap_hs(lo)
        rows = capacity(d, lo).order(hs)
        n = 2*len(hs)+1
        M = np.zeros((n, n))
        for j in range(len(hs)):
            K = rows[j][1]
            ix = [2*j, 2*j+1, n-1]
            M[np.ix_(ix, ix)] += K
        return M
    if file == "joint_split.py" and line == 56:
        sz, dg, edge = loc["o"], loc["d"], loc["edge"]
        keys = loc["columns"][1]
        def fn(o, i):
            M = np.zeros((4+len(keys),)*2)
            mb, mc = [10*sum(p[z] for z in cf.N[i][o[k]]) for k in (1, 2)]
            for j in cf.con[o[1]]:
                if bool(cf.E[i, j]) != edge:
                    continue
                lab = (pair_deg(d, o, j), common(cf, i, j, o[2]))
                v = np.array([t[i], mb, mc, t[j]] + [1.0*(lab == g) for g in keys])
                M += np.outer(v, v)
            return M
        return rmean(T, sz, dg, fn, 4+len(keys))
    if file == "joint_quotient.py" and line == 102:
        sz, dcl = loc["o"], loc["d"]
        groups = loc["groups*"]
        rev = (sz[1], sz[0], sz[2])
        state = loc["state"][1]
        hs = [h for h in groups[rev] if (dcl, h) in state]
        tot = np.zeros((4+len(hs),)*2)
        for o in d.orders:
            if T.size(o) != sz:
                continue
            for i in cf.con[o[0]]:
                if T.deg(o, i) != dcl:
                    continue
                for j in cf.con[o[1]]:
                    if cf.E[i, j]:
                        continue
                    c = d.columns(o, i, j)
                    h = pair_deg(d, o, j)
                    v = 10*np.array([c["w"], c["U"], c["V"], c["z"]] + [c["r"]*(h == g) for g in hs])
                    tot += re(np.outer(np.conj(v), v))
        return tot/T.count[sz]
    if file == "joint_quotient.py" and line in (174, 175):
        cols = loc["columns"]
        shape = loc["shape"]
        tot = 0
        for a in d.aut:         # physical order of the three named contexts
            vec = []
            for (x, dcl), y in cols:
                # class of the named context x, degrees towards the others in increasing index
                v = np.zeros(cf.n+1, complex)
                oth = [k for k in range(3) if k != x]
                for i in cf.con[a[x]]:
                    if tuple(len(cf.N[i][a[k]]) for k in oth) == dcl:
                        v = v + cf.f[i]-p[i]*cf.psi
                vec.append(10*cf.P[a[y]]@v)
            V = np.array(vec).T
            M = gramv(cf, V)
            if line == 175:
                D = np.array([[ya == yb for _, yb in cols] for _, ya in cols])
                M = loc["high"]*D*M - 20*M
            tot = tot + M
        return tot/len(d.aut)
    return "missing"


def mean(T, key, fn, n):
    M = np.zeros((n, n))
    for x in T.pairs.get(key, ()):
        M += fn(*x)
    return M/T.norm(key[0], key[1])


def rmean(T, sz, dg, fn, n):
    M = np.zeros((n, n))
    for x in T.roots.get((sz, dg), ()):
        M += fn(*x)
    return M/T.norm(sz)
