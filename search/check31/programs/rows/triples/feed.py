"""Assign the coordinates used by the seventeen modules from labelled vectors."""
from collections import defaultdict
from math import lcm
import numpy as np
import core
from core import Data, Values, observe, build
import joint_density
import joint_spectral
import joint_swapped
import joint_incidence
import joint_covariance
import joint_quotient
import joint_rectangle_cov
import joint_residual
import joint_scatter
import joint_simplex
import joint_simplex_two
import joint_simplex_energy


def model(records, shape=(10, 10, 11)):
    """The coordinates of the production model, for the given profiles only."""
    s = build(shape, records, twice=True, star=True)
    joint_density.apply(s)
    joint_spectral.apply(s)
    joint_swapped.apply(s)
    joint_incidence.apply(s)
    joint_covariance.apply(s, "full")
    joint_quotient.apply(s)
    joint_rectangle_cov.apply(s, mode="joint")
    joint_residual.apply(s)
    joint_scatter.apply(s, flow=True)
    base = joint_simplex.apply(s)
    extra = joint_simplex_two.apply(s, base)
    joint_simplex_energy.apply(s, base, extra)
    return s, base


def clip34(d):
    return tuple(min(4, max(3, k)) for k in d)


class Roots:
    """Per root vectors, cached: f, g=f/sqrt p, lists and projections in local order."""

    def __init__(self, D):
        self.D = D
        self.c = {}

    def __call__(self, q, i):
        key = q, i
        if key in self.c:
            return self.c[key]
        D = self.D
        A, B, C = q
        f = D.f(i)
        SB, SC = D.S(D.L(i, B)), D.S(D.L(i, C))
        Bf, Cf = D.P(B, f), D.P(C, f)
        L = [f, SB, SC, Bf, Cf, D.P(C, SB), D.P(B, SC), D.P(C, Bf), D.P(B, Cf)]
        self.c[key] = L
        return L


def feed(D, s, base, facts, rng=None):
    V = Values(D, s)
    R = Roots(D)
    re, dot = D.re, D.dot
    p = D.p
    nord = {o: len(q) for o, q in D.orders.items()}

    # --- moments of zero to four labels are not needed by the rows under test
    # --- pair profiles
    swap, scat = defaultdict(float), defaultdict(float)
    wedge2, t2, edge2 = defaultdict(float), defaultdict(float), defaultdict(float)
    Sf = [D.Sop(D.f(i)) for i in range(D.n)]
    for (o, dest, edge, n), rows in facts.items():
        a, b, c = o
        view = s.views[o]
        pr = view.pairs[(0, dest), ((0, 1),) if edge else (), n]
        samples = nord[o] * a * (b if dest else a - 1)
        d, h = pr.degree(), pr.degree(1)
        total = 0
        num = defaultdict(float)
        for q, i, j, cells in rows:
            other = [q[k] for k in range(3) if k != dest]
            assert d == D.deg(i, q[1], q[2]) and h == D.deg(j, *other)
            cols = [D.psi, D.f(i), D.f(j)] + [D.S(cells[k]) for k in pr.cells]
            req = {k: key for key, k in pr.projections.items()}
            for k in range(len(cols), len(pr.g)):
                r, y, m = req[k]
                cols.append(D.P(cells[y, m], D.f((i, j)[r])))
            X = np.array(cols).T
            total = total + 10 * (X.conj().T @ D.G @ X).real
            pp = p[i] * p[j]
            num["product"] += 100 * pp
            if edge:
                z = abs(D.G[i, j]) ** 2 / pp
                num["square"] += z
                num["energy"] += 10 * p[i] * z
                num["t2"] += 100 * p[i] ** 2
                num["X2"] += 100 * abs(D.G[i, j]) ** 2
                num["fourth"] += z * z
                cols = edge_columns(D, R, q, i, j, True)
                M = 100 * np.real(np.outer(cols.conj(), cols)) / pp
                num["inc"] = num["inc"] + M
            else:
                u = dot(D.f(j), D.P(q[1 + dest], D.f(i)))
                num["norm"] += abs(u) ** 2 / pp
                num["t2"] += 100 * p[i] ** 2
                num["t2j"] += 100 * p[j] ** 2
                if not dest:
                    v = dot(D.f(j), D.P(q[2], D.f(i)))
                    w = dot(Sf[j], Sf[i])
                    num["norm_other"] += abs(v) ** 2 / pp
                    num["mix"] += (np.conj(u) * v).real / pp
                    num["path_norm"] += abs(w) ** 2 / pp
                    num["path_mix"] += (np.conj(u) * w).real / pp
                    num["path_mix_other"] += (np.conj(v) * w).real / pp
            # swapped sums: X is the local context 1 + dest
            SX = R(q, i)[1 + dest]
            key = joint_swapped.swap_key(pr, dest)
            assert key[2] == clip34(d)
            x = dot(D.f(j), SX)
            swap[o, dest, key, "norm"] += 10 * abs(x) ** 2 / p[j] / samples
            if not dest:
                y = dot(D.f(j), R(q, i)[2])
                swap[o, dest, key, "mix"] += 10 * (np.conj(x) * y).real / p[j] / samples
        k = len(rows)
        V.put(pr.r, k / samples, "r")
        for x in range(len(pr.g)):
            for y in range(len(pr.g)):
                V.put(pr.g[x][y], total[x, y] / samples, "pair gram")
        if edge:
            V.put(view.energy[n], num["energy"] / samples, "energy")
            V.put(joint_spectral.pair(s, o, pr, "square"), num["square"] / samples, "square")
            V.put(joint_spectral.pair(s, o, pr, "product"), num["product"] / samples, "product")
            V.put(joint_covariance.moment(s, o, pr), num["t2"] / samples, "t2 edge")
            V.put(s.var("path_edge", joint_density.key(view, pr)), num["X2"] / samples, "path_edge")
            V.put(s.var("wedge_fourth", joint_density.key(view, pr)), num["fourth"] / samples, "fourth")
            for x in range(5):
                for y in range(5):
                    V.put(s.incidence_edges[o, d, h][x][y], num["inc"][x, y] / samples, "inc_edge")
        else:
            names = ["product", "norm"]
            if not dest:
                names += ["norm_other", "mix", "path_norm", "path_mix", "path_mix_other"]
            for name in names:
                V.put(joint_spectral.pair(s, o, pr, name), num[name] / samples, name)
            V.put(joint_covariance.moment(s, o, pr), num["t2"] / samples, "t2")
            V.put(joint_covariance.moment(s, o, pr, True), num["t2j"] / samples, "t2 partner")

    # --- scatter energies: root x in A, y in A or C, middle context B of o
    for o, qs in D.orders.items():
        a, b, c = o
        for dest in (0, 1):
            w = o if not dest else (a, c, b)
            samples = nord[o] * a * (c if dest else a - 1)
            for (o2, dst, edge, n), rows in facts.items():
                if o2 != w or dst != dest or edge:
                    continue
                pr = s.views[w].pairs[(0, dest), (), n]
                key = joint_swapped.swap_key(pr, dest)
                for q, x, y, cells in rows:
                    mid = q[1 + dest]
                    common = D.L(x, mid) & D.L(y, mid)
                    private = D.L(y, mid) - D.L(x, mid)
                    for hit, L in ((True, common), (False, private)):
                        if L:
                            E = sum(10 * abs(D.G[u, y]) ** 2 / p[y] for u in L)
                            scat[o, dest, key, hit, "energy"] += E / samples

    # --- root averages
    roots = defaultdict(list)
    for o, qs in D.orders.items():
        for q in qs:
            for i in D.ctx[q[0]]:
                roots[o, D.deg(i, q[1], q[2])].append((q, i))
    for (o, d), rows in roots.items():
        n = nord[o] * o[0]
        val = defaultdict(float)
        T, A, S = 0, 0, 0
        N5 = 0
        for q, i in rows:
            L = R(q, i)
            X = np.array(L).T
            T = T + 100 * (X.conj().T @ D.G @ X).real
            Y = np.array([D.P(q[0], x) for x in L]).T
            A = A + 100 * (Y.conj().T @ D.G @ Y).real
            Z = np.array([D.Sop(x) for x in L[1:5]]).T
            S = S + 100 * (Z.conj().T @ D.G @ Z).real
            t = 10 * p[i]
            f, SB, SC, u, v = L[:5]
            m1, m2 = 10 * p[list(D.L(i, q[1]))].sum(), 10 * p[list(D.L(i, q[2]))].sum()
            q1, q2 = re(u, u) / p[i], re(v, v) / p[i]
            Au = D.P(q[0], u)
            B = k = 0.0
            for j in D.ctx[q[0]]:
                if j != i:
                    w = dot(Sf[j], Sf[i]) / np.sqrt(p[i] * p[j])
                    B += abs(w) ** 2
                    k += (np.conj(dot(D.f(j), u)) * w).real / np.sqrt(p[i] * p[j])
            data = dict(r=1, t=t, q=q1, w=t * q1, m=m1, y=t * m1, K=re(Au, Au) / p[i],
                        U=re(Au, v) / p[i], C=re(D.P(q[2], u), u) / p[i], diag=q1 * q1,
                        diag_mix=q1 * q2, X=re(D.P(q[2], u), D.P(q[1], v)) / p[i], k=k, B=B,
                        qm=q1 * m1, qm_other=q1 * m2, mass2=m1 * m1, mass_mix=m1 * m2, second=t * t)
            for name, x in data.items():
                val[name] += x
            for j in D.sym[q[1]] - D.N[i]:
                cols = edge_columns(D, R, q, i, j, False)
                N5 = N5 + 100 * np.real(np.outer(cols.conj(), cols)) / (p[i] * p[j])
            val["rect"] += sum(10 * p[j] * 10 * D.G[i, j].real for j in D.L(i, q[1]))
        for name, x in val.items():
            if name == "rect":
                V.put(s.var("rect_mix", o, d), x / n, "rect_mix")
            else:
                V.put(joint_spectral.root(s, o, d, name), x / n, "root " + name)
        FT, FA, FR = s.incidence_parts[o, d]
        for x in range(9):
            for y in range(9):
                V.put(FT[x][y], T[x, y] / n, "T")
                V.put(FA[x][y], A[x, y] / n, "A")
        for (x, y), form in FR.items():
            V.put(form, S[x - 1, y - 1] / n, "R")
        for (x, y) in ((1, 3), (2, 4), (3, 3), (4, 4), (5, 6), (5, 8), (6, 7), (7, 8)):
            name = o, "twice", d, (x, y)
            if name in s.ids:
                i1, i2 = (x + 4, y + 4) if x < 5 else (x, y)
                V.put(core.Form({s.ids[name]: 1}), T[i1, i2] / n / 10, "twice")
        for x in range(5):
            for y in range(5):
                V.put(s.incidence_N[o, d][x][y], N5[x, y] / n, "inc_nonedge")
        # simplex columns: x root, side A or C, h common B neighbours
        simp = defaultdict(float)
        for q, i in rows:
            S1 = D.L(i, q[1])
            RR = D.S(S1)
            W = {}
            f = D.f(i)
            Bf = R(q, i)[3]
            for side, ctx in ((0, q[0]), (1, q[2])):
                for y in D.ctx[ctx]:
                    M = D.L(y, q[1]) & S1
                    if y == i or not M:
                        continue
                    h = len(M)
                    z0, z1 = W.setdefault((side, h), [np.zeros(D.n, complex), np.zeros(D.n, complex)])
                    z0 += D.f(y)
                    z1 += D.P([y], RR)
                    simp[side, h, "norm"] += 10 * abs(dot(D.f(y), RR)) ** 2 / p[y]
                    simp[side, h, "energy"] += sum(10 * abs(D.G[u, y]) ** 2 / p[y] for u in M)
                    simp[(side, h), "D"] += sum(
                        10 * D.G[u, i].real * abs(D.G[u, y]) ** 2 / (p[u] * p[y]) for u in S1)
            for (side, h), (z0, z1) in W.items():
                simp[(side, h), "U"] += 10 * re(Bf, z1)
            simp["x", "D"] += sum(10 * D.G[u, i].real * abs(D.G[u, i]) ** 2 / (p[u] * p[i]) for u in S1)
            for side, ctx in ((0, q[0]), (1, q[2])):
                simp[side, "Z"] += 10 * p[i] * sum(
                    abs(D.G[u, i]) ** 2 / (p[u] * p[i]) * re(D.P(ctx, D.f(u)), D.f(u)) / p[u] for u in S1)
            for (sa, h), za in W.items():
                for (sc, k), zc in W.items():
                    if sa == 0 and sc == 1:
                        for x in (0, 1):
                            for y in (0, 1):
                                simp["cross", h, k, x, y] += 10 * re(za[x], zc[y])
        for name in list(s.ids):
            if name[:3] == ("simplex", o, d):
                rest = name[3:]
                key = rest if len(rest) == 3 else ("cross", *rest)
                V.put(s.var(*name), simp[key] / n, "simplex")
            elif name[:3] == ("simplex_energy", o, d):
                V.put(s.var(*name), simp[name[3:]] / n, "simplex_energy")
    for name in list(s.ids):
        if name[0] == "swap":
            V.put(s.var(*name), swap[name[1:]], "swap")
        elif name[0] == "scatter":
            V.put(s.var(*name), scat[name[1:]], "scatter")
        elif name[:2] == ("spectral", "word"):
            _, _, o, d, word = name
            x = 0.0
            for q, i in roots[o, d]:
                v = D.f(i)
                for letter in reversed(word):
                    v = D.P(q["abc".index(letter)], v)
                x += re(D.f(i), v) / p[i]
            V.put(s.var(*name), x / (nord[o] * o[0]), "word")

    # --- class products
    groups = {o: joint_spectral.degrees(v) for o, v in s.views.items()}
    for o, qs in D.orders.items():
        table = joint_quotient.cross(s, "full", o, groups)
        for (d, h), forms in table.items():
            x = np.zeros(3)
            for q in qs:
                U = [i for i in D.ctx[q[0]] if D.deg(i, q[1], q[2]) == d]
                W = [j for j in D.ctx[q[1]] if D.deg(j, q[0], q[2]) == h]
                u = 10 * (D.S(U) - p[U].sum() * D.psi)
                w = 10 * (D.S(W) - p[W].sum() * D.psi)
                x += [re(D.P(q[1], u), D.P(q[0], w)), re(D.P(q[2], u), D.P(q[0], w)),
                      re(D.P(q[1], u), D.P(q[2], w))]
            for form, y in zip(forms, x / len(qs)):
                V.put(form, y, "quotient")
    V.roots = roots
    V.R = R
    V.facts = facts
    V.Sf = Sf
    return V


def edge_columns(D, R, q, i, j, edge):
    """<f_j, w> for w = f_i (edge) or B C f_i (nonedge), J f_i, (1-A)B f_i, (1-A)C f_i, C B f_i."""
    L = R(q, i)
    u, v = L[3], L[4]
    first = L[0] if edge else L[8]
    cols = [first, D.J(L[0]), u - D.P(q[0], u), v - D.P(q[0], v), L[7]]
    return np.array([D.dot(D.f(j), w) for w in cols])


def equations(V, rows, tol=1e-8):
    """Largest residual among the equations all of whose coordinates are assigned."""
    n = skipped = 0
    worst = 0
    for row in rows:
        if any(c and i not in V.v for i, c in row.items()):
            skipped += 1
            continue
        size = 1 + sum(abs(c * V.v[i]) for i, c in row.items())
        worst = max(worst, abs(V(row)) / size)
        n += 1
    assert worst < tol, worst
    return n, skipped, worst


def prepare(N, seed, extreme=False, zeros=3, size=0.05):
    rng = np.random.default_rng(seed)
    p = core.masses(rng, extreme)
    G, gone = core.gram(rng, N, p, zeros, size)
    D = Data(N, p, G)
    D.zero_edges = gone
    return attach(D)


def attach(D):
    facts = observe(D)
    s, base = model(set(facts), D.shape)
    V = feed(D, s, base, facts)
    V.base = base
    return D, s, V
