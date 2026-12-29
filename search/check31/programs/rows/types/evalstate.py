"""Own evaluator of the averaged coordinates on an explicit three-partite graph with formal Gram data.

Data: 31 events in contexts of sizes 10,10,11, a triangle-free graph N, masses p>0 with sum one in every
context, and real numbers W_ij=<f_i,f_j> supported on the edges with sum_{j in Y} W_ij = p_i for both other
contexts Y (the state equations).  All coordinates are bilinear or rational in W, so every linear IDENTITY of
the model has to hold on such data.  Signs are a separate matter (W need not be positive semidefinite).

Every quantity is computed from its definition.  From the audited code only the naming functions are used
(which variable carries which pair type), never the relations.
"""
import sys
from itertools import permutations
import numpy as np

import os; R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../../unequal")
if R not in sys.path:
    sys.path.insert(0, R)

CTX = (tuple(range(10)), tuple(range(10, 20)), tuple(range(20, 31)))
SIZE = (10, 10, 11)


def weights(N, rng, spread=0.05, noise=0.02):
    """Random masses close to uniform and random edge weights with the prescribed sums."""
    p = np.empty(31)
    for c in CTX:
        v = 1 + spread * rng.uniform(-1, 1, len(c))
        p[list(c)] = v / v.sum()
    assert p.max() <= 1 / 9
    W = np.diag(p)
    for x, y in ((0, 1), (0, 2), (1, 2)):
        E = [(i, j) for i in CTX[x] for j in CTX[y] if j in N[i]]
        M = np.zeros((len(CTX[x]) + len(CTX[y]), len(E)))
        for k, (i, j) in enumerate(E):
            M[CTX[x].index(i), k] = 1
            M[len(CTX[x]) + CTX[y].index(j), k] = 1
        rhs = np.concatenate([p[list(CTX[x])], p[list(CTX[y])]])
        w0 = rng.normal(size=len(E)) * noise
        w = w0 + np.linalg.pinv(M) @ (rhs - M @ w0)
        assert np.abs(M @ w - rhs).max() < 1e-12
        for (i, j), v in zip(E, w):
            W[i, j] = W[j, i] = v
    return p, W


class Data:
    def __init__(self, N, p, W, ctx=CTX):
        self.N, self.p, self.W, self.ctx = N, p, W, ctx
        n = len(p)
        self.n = n
        self.of = {i: s for s, c in enumerate(ctx) for i in c}
        self.D = []
        for c in ctx:
            v = np.zeros(n)
            v[list(c)] = 1 / p[list(c)]
            self.D.append(np.diag(v))
        self.P = [D @ W for D in self.D]  # projections in coefficients of the f's
        self.I = np.eye(n)
        self.beta = W / np.sqrt(np.outer(p, p))
        # B2[s][i,j] = <f_i, P_s f_j>
        self.B2 = [W @ D @ W for D in self.D]
        self.lists = [[tuple(j for j in c if j in N[i]) for c in ctx] for i in range(n)]

    def degree(self, i, order):
        """Degrees of i towards the two other contexts in the given physical order."""
        s = self.of[i]
        return tuple(len(self.lists[i][t]) for t in order if t != s)

    def summed(self, idx):
        v = np.zeros(self.n)
        v[list(idx)] = 1
        return v

    def part(self, idx, v):
        """Projection of the coefficient vector v to the span of the events idx (one context)."""
        g = self.W @ v
        out = np.zeros(self.n)
        for i in idx:
            out[i] = g[i] / self.p[i]
        return out

    def dot(self, u, v):
        return float(u @ self.W @ v)


def physical(o, sizes=SIZE):
    return [q for q in permutations(range(3)) if tuple(sizes[i] for i in q) == o]


class Values:
    """Assignment of variables.  Conflicting assignments are recorded."""

    def __init__(self, s):
        self.s = s
        self.n0 = len(s.ids)
        self.v = {0: 1.0}
        self.checks = 0
        self.worst = 0.0
        self.where = None

    def set(self, form, val, tag=None):
        items = [(i, c) for i, c in form.items() if c]
        if any(i >= self.n0 for i, _ in items):
            return
        if len(items) == 1 and items[0][0] not in self.v:
            i, c = items[0]
            self.v[i] = val / c
            return
        self.checks += 1
        have = sum(c * self.v[i] for i, c in items)
        if abs(have - val) > self.worst:
            self.worst, self.where = abs(have - val), tag

    def known(self, form):
        return all(i in self.v for i, c in form.items() if c)

    def __call__(self, form):
        return sum(c * self.v[i] for i, c in form.items() if c)

    def scale(self, form):
        return sum(abs(c * self.v[i]) for i, c in form.items() if c)


def pair_values(s, A, V):
    """Everything attached to an ordered pair of events."""
    from joint_spectral import pair
    from joint_covariance import moment
    from joint_density import key as edge_key
    W, p = A.W, A.p
    t = 10 * p
    for o, view in s.views.items():
        phys = physical(o, tuple(len(c) for c in A.ctx))
        acc, num, sc = {}, {}, {}
        degs = {}
        for q in phys:
            ca, cb, cc = (A.ctx[k] for k in q)
            for dest in (0, 1):
                w = 1 / (len(phys) * len(ca) * (len(A.ctx[q[dest]]) - (dest == 0)))
                for i in ca:
                    for j in A.ctx[q[dest]]:
                        if i == j:
                            continue
                        cells = {}
                        counts = []
                        for k in range(3):
                            row = []
                            c = [y for y in A.ctx[q[k]] if y != i and y != j]
                            for mask in (1, 2, 3):
                                z = [y for y in c if (y in A.N[i]) == bool(mask & 1) and (y in A.N[j]) == bool(mask & 2)]
                                row.append(len(z))
                                if z:
                                    cells[k, mask] = z
                            counts.append(tuple(row))
                        edge = j in A.N[i]
                        name = ((0, dest), ((0, 1),) if edge else (), tuple(counts))
                        P = view.pairs[name]
                        key = o, name
                        vec = [None] * len(P.g)
                        vec[0] = A.summed(ca)
                        vec[1] = A.I[i]
                        vec[2] = A.I[j]
                        for k, u in enumerate(P.cells, 3):
                            vec[k] = A.summed(cells[u])
                        for (r, k, mask), pos in P.projections.items():
                            vec[pos] = A.part(cells[k, mask], A.I[(i, j)[r]])
                        M = np.array(vec)
                        G = M @ W @ M.T
                        # psi replaced by the state equations for its own row
                        acc[key] = acc.get(key, 0) + w * 10 * G
                        num[key] = num.get(key, 0) + w
                        x = [t[i] * t[j], t[i] ** 2, t[j] ** 2]
                        if edge:
                            z = A.beta[i, j] ** 2
                            x += [z, z * z, 100 * W[i, j] ** 2, 10 * W[i, j] ** 2 / p[j]]
                        else:
                            f = np.sqrt(p[i] * p[j])
                            b = A.B2[q[1]][i, j] / f
                            c = A.B2[q[2]][i, j] / f
                            bc = (W @ A.D[q[1]] @ W @ A.D[q[2]] @ W)
                            rho = 4 * (bc[i, j] + bc[j, i]) / f - 9 * f
                            x += [b * b, c * c, b * c, b * rho, c * rho, rho * rho]
                        sc[key] = sc.get(key, 0) + w * np.array(x)
        for name, P in view.pairs.items():
            key = o, name
            G = acc.get(key)
            if G is None:
                G = np.zeros((len(P.g), len(P.g)))
            V.set(P.r, num.get(key, 0.0), ("r", key))
            for a in range(len(P.g)):
                for b in range(a + 1):
                    f = P.g[a][b]
                    if any(f.values()):
                        V.set(f, G[a, b], ("g", key, a, b))
                    elif abs(G[a, b]) > 1e-12:
                        raise ValueError(("nonzero entry declared zero", key, a, b))
            x = sc.get(key)
            if x is None:
                x = np.zeros(9)
            V.set(pair(s, o, P, "product"), x[0], ("product", key))
            V.set(moment(s, o, P), x[1], ("t2", key))
            V.set(moment(s, o, P, True), x[2], ("t2'", key))
            if P.edges:
                k = edge_key(view, P)
                V.set(pair(s, o, P, "square"), x[3], ("square", key))
                V.set(s.var("wedge_fourth", k), x[4], ("fourth", key))
                V.set(s.var("path_edge", k), x[5], ("path_edge", key))
                V.set(view.energy[P.counts], x[6], ("energy", key))
            else:
                dest = P.colours[1]
                if dest:
                    if P.counts[2][2]:
                        V.set(pair(s, o, P, "norm"), x[4], ("norm", key))
                    continue
                if P.counts[1][2]:
                    V.set(pair(s, o, P, "norm"), x[3], ("norm", key))
                    V.set(pair(s, o, P, "path_mix"), x[6], ("path_mix", key))
                if P.counts[2][2]:
                    V.set(pair(s, o, P, "norm_other"), x[4], ("norm'", key))
                    V.set(pair(s, o, P, "path_mix_other"), x[7], ("path_mix'", key))
                if P.counts[1][2] and P.counts[2][2]:
                    V.set(pair(s, o, P, "mix"), x[5], ("mix", key))
                V.set(pair(s, o, P, "path_norm"), x[8], ("path_norm", key))


def root_table(A, x, q):
    """All root quantities at x with physical order q=(A,B,C)."""
    W, p, t = A.W, A.p, 10 * A.p
    a, b, c = q
    S, T = A.lists[x][b], A.lists[x][c]
    fx = A.I[x]
    RR, TT = A.summed(S), A.summed(T)
    PB, PC, PA = A.P[b], A.P[c], A.P[a]
    out = {}
    qb = A.dot(fx, PB @ fx) / p[x]
    qc = A.dot(fx, PC @ fx) / p[x]
    mb, mc = t[list(S)].sum(), t[list(T)].sum()
    out["root"] = {"r": 1, "t": t[x], "second": t[x] ** 2, "q": qb, "w": t[x] * qb, "m": mb, "y": t[x] * mb,
                   "K": A.dot(PB @ fx, PA @ PB @ fx) / p[x], "U": A.dot(PB @ fx, PA @ PC @ fx) / p[x],
                   "C": A.dot(PB @ fx, PC @ PB @ fx) / p[x], "X": A.dot(PC @ PB @ fx, PB @ PC @ fx) / p[x],
                   "diag": qb * qb, "diag_mix": qb * qc, "qm": qb * mb, "qm_other": qb * mc, "mass2": mb * mb,
                   "mass_mix": mb * mc}
    lead = [fx, RR, TT, PB @ fx, PC @ fx, PC @ RR, PB @ TT, PC @ PB @ fx, PB @ PC @ fx]
    L = np.array(lead)
    out["lead"] = L @ W @ L.T
    PL = np.array([PA @ v for v in lead])
    out["A"] = PL @ W @ PL.T
    out["P"] = {"a": PA, "b": PB, "c": PC}
    # nonadjacent B events: scalars w,r,U,V,z
    rows = []
    for j in A.ctx[b]:
        if j in S:
            continue
        gj = A.I[j]
        n = np.sqrt(p[x] * p[j])

        def d(v):
            return A.dot(gj, v) / n

        rows.append([d(PC @ fx), n, d(PB @ fx - PA @ PB @ fx), d(PC @ fx - PA @ PC @ fx), d(PC @ PB @ fx)])
    rows = np.array(rows)
    out["nonedge"] = rows.T @ rows
    # simplex groups
    groups = {}
    for side, ctx in ((0, a), (1, c)):
        for y in A.ctx[ctx]:
            if y != x:
                h = len(set(A.lists[y][b]) & set(S))
                if h:
                    groups.setdefault((side, h), []).append(y)
    X = {}
    for g, ys in groups.items():
        X[g, 0] = A.summed(ys)
        X[g, 1] = A.part(ys, RR)
    out["groups"], out["X"] = groups, X
    z = A.beta ** 2
    alpha = {u: W[u, x] for u in S}
    out["D"] = {g: sum(alpha[u] * z[u, ys].sum() for u in S) for g, ys in groups.items()}
    out["D"]["x"] = sum(alpha[u] * z[u, x] for u in S)
    out["E"] = {g: sum(p[u] * z[u, ys].sum() for u in S) for g, ys in groups.items()}
    out["norm"] = {g: A.dot(X[g, 1], X[g, 1]) for g in groups}
    out["U"] = {g: A.dot(PB @ fx, X[g, 1]) for g in groups}
    qa = {u: A.dot(A.I[u], PA @ A.I[u]) / p[u] for u in S}
    qq = {u: A.dot(A.I[u], PC @ A.I[u]) / p[u] for u in S}
    out["Z"] = [p[x] * sum(z[x, u] * qa[u] for u in S), p[x] * sum(z[x, u] * qq[u] for u in S)]
    out["rect_mix"] = sum(t[u] * 10 * W[u, x] for u in S)
    return out


def root_values(s, A, V):
    from joint_spectral import root, SCALE
    sizes = tuple(len(c) for c in A.ctx)
    names = set(s.ids)
    tables = {}
    for o, view in s.views.items():
        phys = physical(o, sizes)
        for q in phys:
            for x in A.ctx[q[0]]:
                d = A.degree(x, q)
                tables.setdefault((o, d), []).append(root_table(A, x, q) | {"x": x})
    A.tables = tables
    share = {o: 1 / (len(physical(o, sizes)) * o[0]) for o in s.views}

    def avg(o, d, f):
        return share[o] * sum(f(r) for r in tables.get((o, d), ()))

    for o, view in s.views.items():
        for d in sorted({p.degree() for p in view.rows(0)}):
            for name in ("r", "t", "second", "q", "w", "m", "y", "K", "U", "C", "X", "diag", "diag_mix", "qm", "qm_other", "mass2", "mass_mix"):
                V.set(root(s, o, d, name), avg(o, d, lambda r: r["root"][name]), ("root", name, o, d))
    for k in list(s.ids):
        form = {s.ids[k]: 1}
        if k[:2] == ("spectral", "word"):
            o, d, u = k[2:]

            def f(r):
                v = A.I[r["x"]]
                for c in reversed(u):
                    v = r["P"][c] @ v
                return A.dot(A.I[r["x"]], v) / A.p[r["x"]]

            V.set(form, avg(o, d, f), k)
        elif k[0] == "inc_A":
            o, d, i, j = k[1:]
            V.set(form, avg(o, d, lambda r: r["A"][i, j]), k)
        elif len(k) == 4 and k[1] == "twice":
            o, _, d, (i, j) = k
            if max(i, j) <= 4:  # name of <v_i, P_Y v_j> with v_{j+4} = P_Y v_j (twice.py, aux)
                j += 4
            V.set(form, 10 * avg(o, d, lambda r: r["lead"][i, j]), k)
        elif k[0] == "inc_nonedge":
            o, d, i, j = k[1:]
            V.set(form, avg(o, d, lambda r: r["nonedge"][i, j]), k)
        elif k[0] == "rect_mix":
            o, d = k[1:]
            V.set(form, avg(o, d, lambda r: r["rect_mix"]), k)
        elif k[0] == "simplex" and len(k) == 7:
            o, d, h, l, i, j = k[1:]
            V.set(form, 10 * avg(o, d, lambda r: A.dot(r["X"][(0, h), i], r["X"][(1, l), j])
                                 if ((0, h), i) in r["X"] and ((1, l), j) in r["X"] else 0.0), k)
        elif k[0] == "simplex":
            o, d, side, h, kind = k[1:]
            V.set(form, 10 * avg(o, d, lambda r: r["norm" if kind == "norm" else "E"].get((side, h), 0.0)), k)
        elif k[0] == "simplex_energy":
            o, d, g, kind = k[1:]
            if kind == "Z":
                V.set(form, 10 * avg(o, d, lambda r: r["Z"][g]), k)
            else:
                V.set(form, 10 * avg(o, d, lambda r: r[kind].get(g, 0.0)), k)


def edge_values(s, A, V):
    """Edge classes: wedge_second and the incidence table on edges by degrees."""
    sizes = tuple(len(c) for c in A.ctx)
    W, p = A.W, A.p
    acc = {}
    for o in s.views:
        phys = physical(o, sizes)
        for q in phys:
            PA, PB, PC = (A.P[k] for k in q)
            for i in A.ctx[q[0]]:
                fi = A.I[i]
                u, v, w = PB @ fi, PC @ fi, PC @ PB @ fi
                U, X, Z = u - PA @ u, v - PA @ v, w
                for j in A.lists[i][q[1]]:
                    n = np.sqrt(p[i] * p[j])
                    gj = A.I[j]
                    row = np.array([A.beta[i, j], n, A.dot(gj, U) / n, A.dot(gj, X) / n, A.dot(gj, Z) / n])
                    d = A.degree(i, q)
                    h = A.degree(j, (q[1], q[0], q[2]))
                    k = (o, d, h)
                    M, t2 = acc.get(k, (0, 0))
                    f = 1 / (len(phys) * o[0] * o[1])
                    acc[k] = M + f * np.outer(row, row), t2 + f * 100 * p[i] ** 2
    for k in list(s.ids):
        if k[0] == "inc_edge":
            o, d, h, i, j = k[1:]
            M = acc.get((o, d, h))
            V.set({s.ids[k]: 1}, 0.0 if M is None else M[0][i, j], k)
        elif k[0] == "wedge_second":
            M = acc.get(k[1:])
            V.set({s.ids[k]: 1}, 0.0 if M is None else M[1], k)


def assign(s, A):
    V = Values(s)
    pair_values(s, A, V)
    root_values(s, A, V)
    edge_values(s, A, V)
    return V
