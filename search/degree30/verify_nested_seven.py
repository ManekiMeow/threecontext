"""Exclude a pair nested inside a triple opposite a (7,2) event.

Contexts in the proof are C for the rows, B for the pair and A for the
seven neighbours. The fixed-vertex calculation uses the local convention
of verify_seven_leaf, in order C, A, B (side numbers 0,1,2).
"""

from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import lcm
import gzip
import json
from pathlib import Path

from model import Form, System, total
from verify import residual
from verify_leaf import principal, zeros, ZERO
from verify_seven_leaf import Local, FIXED, CONTEXTS, N


class Nested(Local):
    """Fixed labels x, b, d, u, v, w. Only the first two W columns exchange."""

    swap = (3, 4)
    all_blocks = True

    def __init__(self, k, m):
        System.__init__(self)
        self.edges = {(0, 1), (0, 2), (1, 3), (1, 4), (2, 3), (2, 4), (2, 5)}
        self.base = [()] + [(i,) for i in range(N)]
        self.base.extend((i, -1 - c) for i in range(N) for c in range(3) if CONTEXTS[i] != c)
        for i, j in sorted(self.edges):
            self.base.extend([(i, j), (j, i)])
        self.g = self.gram(None, ())
        self.extra = {}
        for c in range(3):
            self.extend(c)
        # Redundant nonnegative sum of a mass surplus and a variance.
        mass = total(self.g((i,), ()) for i in FIXED[2])
        self.pos.append(1000 * (mass - self.one) + 100 * self.variance(self.g, FIXED[2], 2))
        for d, size in [((1, 2), k), ((1,), m), ((), 9 - k - m)]:
            data = [h for pat, h in self.extra.items() if tuple(v for v in pat if v < 3) == d]
            for u, v in combinations_with_replacement(self.base, 2):
                self.eq.append(total(h(u, v) for h in data) - size * self.g(u, v))
        self.eq = [f for f in self.eq if any(f.values())]

    def patterns(self, c):
        for pat in super().patterns(c):
            if c == 0 and not all(
                i in pat or any((i, j) in self.edges for j in pat) for i in [1, 2]
            ):
                continue
            yield pat

    def gram(self, c, pat):
        g = super().gram(c, pat)
        if c == 0:
            self.extra[pat] = g
        return g


def lift(q, l):
    return Form({k + l: v for k, v in q.items()})


def couple(A, B, f):
    return total(f(a, b) for a in A for b in B)


def diag(rows):
    return combinations_with_replacement(rows, 2)


class Pair:
    """Two rows and x. In each cell 0 is its sum, 1,2,3 project x,y,z."""

    def __init__(q, s, i, j, flag):
        q.s = s
        q.i = i
        q.j = j
        q.flag = flag

        @lru_cache(None)
        def var(*keys):
            return s.var("AP", i, j, q.flag, *keys)

        q.r = r = var("c")
        q.t = t = [var("t", k) for k in range(3)]
        s.pos.extend([r, 44 * t[0] - 3 * r, 2 * r - 3 * t[0], total(t) - 2 * r])
        for k in (1, 2):
            s.pos.extend([r - t[k], t[0] + t[k] - r])
        flag = dict(zip(s.choices, flag))
        q.count = {}
        q.h = {}
        q.cells = {}
        L = [0, 1, 2, 3]
        for g in s.Y:
            for m in s.masks(g, i, j):
                b = flag.get(g, -1) if m == 3 else -1
                if b == 0:
                    continue
                u = s.marks(g, m)
                q.cells[g, m] = u
                for a, c in diag(u):
                    q.h[g, m, a, c] = q.h[g, m, c, a] = var(g, m, a, c)
                L.extend((g, m, a) for a in u)
                if len(s.masks(g, i, j)) == 1:
                    cnt = s.N[g] * r
                elif b > 0 and b < s.cap:
                    cnt = b * r
                else:
                    cnt = var("n", g, m)
                    s.pos.extend([cnt - max(0, b) * r, s.N[g] * r - cnt])
                q.count[g, m] = cnt
                M = q.h[g, m, 0, 0]
                s.pos.extend([cnt - M, M - cnt + r, 44 * M - 3 * cnt])
            s.eq.append(total(n for (h, m), n in q.count.items() if h == g) - s.N[g] * r)

        def h(g, m, a, c):
            return q.h.get((g, m, a, c), ZERO)

        def G(u, v):
            if type(u) == int and type(v) == int:
                if u == v == 0:
                    return 9 * r
                if u == v or not min(u, v):
                    return t[max(u, v) - 1]
                return ZERO
            if type(v) == int:
                return G(v, u)
            b, n, y = v
            if type(u) == int:
                return h(b, n, u, y)
            a, m, x = u
            if a == b:
                return h(a, m, x, y) if m == n else ZERO
            if s.opp[a] == s.opp[b] or (m & n) or s.complete(a, b):
                return ZERO
            if a > b:
                return G(v, u)
            return var("mix", u, v)

        q.G = G
        q.aux = aux = {}
        q.ch = {}
        for y, groups in enumerate(s.groups):
            full = [(g, m, 0) for g, m in q.cells if g in groups]
            for k in L:
                s.eq.append(total(G(k, v) for v in full) - G(0, k))
            for d in (1, 2, 3):
                selected = [(g, m) for g, m in q.cells if g in groups and d in q.cells[g, m]]
                aux[y, d, 0] = [(g, m, 0) for g, m in selected]
                aux[y, d, 1] = [(g, m, d) for g, m in selected]
                cnt = total(q.count[p] for p in selected)
                q.ch[y, d] = cnt
                if d == 1:
                    continue
                s.pos.extend([cnt - r, 8 * r - cnt])

            s.pos.append(9 * r - total(h(g, m, 0, 0) for (g, m) in q.cells if g in groups and m))
        for d, gr in [(2, i), (3, j)]:
            s.pos.append(9 * r - q.ch[0, d] - q.ch[1, d])
            for required in s.required.get(gr, ()):
                s.pos.append(
                    total(n for (g, m), n in q.count.items() if g in required and m & (1 << (d - 2))) - r
                )
        if not any(m == 3 for g, m in q.cells):
            s.pos.extend([9 * r - 9 * t[d] - t[3 - d] for d in (1, 2)])
        P = [sum([aux[y, d, 1] for d in (1, 2, 3)], []) for y in range(2)]
        s.pos.append(6 * (9 * r - total(t)) - 8 * (9 * r - 2 * total(t) + couple(*P, G)))
        # remove 2 context sums
        omit = [(6, 0, 0), (7, 0, 0)]
        U = [v for v in L if v not in omit]
        s.blocks.append([[G(u, v) for v in U] for u in U])


class Coupled(System):
    """Row groups x, P, L, Q are 0..3. Column groups b,d,R,H,U,w are 4..9."""

    def __init__(s, k, m):
        super().__init__()
        s.cap = 1
        s.choices = (6, 7)
        s.groups = ((4, 5, 6), (7, 8, 9))
        s.Y = sum(s.groups, ())
        s.opp = {v: t for t, l in enumerate(s.groups) for v in l}
        s.N = [1, k, m, 9 - k - m, 1, 1, 8, 7, 2, 1]
        s.I = [a for a in range(4) if s.N[a]]
        # Incidence 0 is absent, 1 is complete, 2 is unspecified.
        # C = x  both  small only  neither
        # B = b, d, R and A = H, U, w
        s.inc = {
            4: (1, 1, 1, 0),
            5: (1, 1, 0, 0),
            6: (0, 2, 2, 2),
            7: (1, 2, 2, 2),
            8: (0, 0, 0, 2),
            9: (0, 0, 1, 2),
        }
        s.required = {3: [(8,)]}
        s.build_tables()

    def build_tables(s):
        """Shared by the nested and two-pair cases. Row groups precede the columns."""
        s.width = len(s.inc[s.Y[0]])
        s.t = [s.var("T", a) for a in range(len(s.N))]
        for i, n in enumerate(s.N):
            s.pos.extend(
                [n * s.one - s.t[i], 44 * s.t[i] - 3 * n * s.one, s.t[i] - (n - 1) * s.one]
            )
        for g in [s.I, *s.groups]:
            s.eq.append(total(s.t[i] for i in g) - 9 * s.one)

        s.table = {g: s.table_for(g) for g in s.Y}
        for t, groups in enumerate(s.groups):
            for i in s.I:
                s.eq.append(
                    total(W[i] for g in groups for c, n, W, E, H in s.table[g].values()) - s.t[i]
                )
        s.pairs = {}
        for i, j in diag(s.I[1:]):
            if i == j and s.N[i] <= 1:
                continue
            ranges = [range(s.cap + 1) if 3 in s.masks(g, i, j) else [0] for g in s.choices]
            R = s.pairs[i, j] = [Pair(s, i, j, f) for f in product(*ranges)]
            s.match(i, j, R)
        s.aggregate()
        s.partners()
        s.columns()
        s.link()
        s.eq = [f for f in s.eq if any(f.values())]
        s.pos = [f for f in s.pos if any(f.values())]

    def complete(s, a, b):
        # Every column of H is orthogonal to b and d.
        return {a, b} in ({4, 7}, {5, 7})

    def marks(s, g, m):
        return [0] + ([1] if s.inc[g][0] else []) + ([2] if m & 1 else []) + ([3] if m & 2 else [])

    def masks(s, g, i, j):
        return [
            a + 2 * b
            for a, b in product([0, 1], repeat=2)
            if all(x == 2 or x == v for x, v in [(s.inc[g][i], a), (s.inc[g][j], b)])
        ]

    def table_for(s, g):
        """Compute column tables indexed by counts in the row groups."""
        tbl = {}
        options = [range(s.N[i] + 1) if x == 2 else (s.N[i] * x,) for i, x in enumerate(s.inc[g])]
        for d in product(*options):
            if not 1 <= sum(d) <= 8:
                continue

            def var(*keys):
                return s.var("M", g, d, *keys)

            c = var("c")
            H = zeros(s.width)
            I = [i for i in range(s.width) if d[i]]
            for i, j in diag(I):
                H[i][j] = H[j][i] = var(i, j)
            if len(I) > 1:
                s.blocks.append(principal(H, I))
            W = [total(row) for row in H]
            E = [H[i][i] if k <= 1 else var("e", i) for i, k in enumerate(d)]
            for i in I:
                if d[i] > 1:
                    s.pos.append(d[i] * E[i] - H[i][i])
            t = total(W)
            s.pos.extend([c - t, 44 * t - 3 * c, c - total(E)])
            k = sum(d)
            if k == 1:
                s.pos.append(9 * c - 25 * t)
            if k == 2:
                s.pos.append(14 * c - 15 * t)
            if k > 4:
                s.pos.append((k - 1) * (10 - k) * c - (9 + 3 * (k - 1)) * t)
            tbl[d] = c, t, W, E, H
        s.eq.extend(
            [
                total(b[0] for b in tbl.values()) - s.N[g] * s.one,
                total(b[1] for b in tbl.values()) - s.t[g],
            ]
        )
        return tbl

    def match(s, i, j, R):
        """Count the pair-cell entries again by the middle column."""
        n = s.N[i]
        m = s.N[j]
        δ = int(i == j)
        s.eq.append(total(q.r for q in R) - n * (m - δ) * s.one)
        for k, t in enumerate([n * (m - δ) * s.t[0], (m - δ) * s.t[i], (n - δ) * s.t[j]]):
            s.eq.append(total(q.t[k] for q in R) - t)
        for g in s.Y:
            for p in s.masks(g, i, j):

                def via(fun):
                    return total(fun(d, *v) for d, v in s.table[g].items())

                def w(d):
                    u = d[i] if p & 1 else n - d[i]
                    v = d[j] if p & 2 else m - d[j]
                    return u * (v - δ * int(p in (0, 3)))

                s.eq.append(
                    total(q.count.get((g, p), ZERO) for q in R) - via(lambda d, z, *_: w(d) * z)
                )
                for a, b in diag(s.marks(g, p)):

                    def val(d, z, t, W, E, H):
                        I = [None, 0, i, j]
                        l = I[a]
                        r = I[b]
                        if (a, b) == (2, 3):
                            return H[i][j] - δ * E[i]
                        mul = w(d)
                        if 2 in (a, b):
                            mul = d[j] - δ if p & 2 else m - d[j]
                        if 3 in (a, b):
                            mul = d[i] - δ if p & 1 else n - d[i]
                        if not a:
                            return mul * (W[r] if b else t)
                        if a == b:
                            return mul * E[l]
                        return mul * H[l][r]

                    s.eq.append(total(q.h.get((g, p, a, b), ZERO) for q in R) - via(val))

    def aggregate(s):
        """Impose both the Gram of group sums and within-group covariance."""
        # deterministic anchors, projections
        U = [-1, 0] + [(g, k) for g in s.Y for k in range(s.inc[g][0] + 1)]
        I = s.I[1:]
        labels = {
            i: [-2]
            + [(g, k) for g in s.Y if s.inc[g][i] for k in ([1] if s.inc[g][i] == 1 else [0, 1])]
            for i in I
        }
        H, lin, diag1, cross = {}, {}, {}, {}
        for (i, j), R in s.pairs.items():
            n, m = s.N[i], s.N[j]
            δ = int(i == j)

            def vec(q, a, l):
                if l == -1:
                    return [0]
                if l == 0:
                    return [1]
                if l == -2:
                    return [a]
                g, k = l
                return [
                    (g, m, a * k) for (h, m), u in q.cells.items() if h == g and (a == 1 or a in u)
                ]

            def ip(a, u, b, v):
                return total(couple(vec(q, a, u), vec(q, b, v), q.G) for q in R)

            def bind(dataset, key, rhs, scalar):
                if key not in dataset:
                    dataset[key] = (scalar, rhs)
                else:
                    g, x = dataset[key]
                    s.eq.append(g * rhs - scalar * x)

            for u, v in diag(U):
                bind(H, (u, v), ip(1, u, 1, v), n * (m - δ))
            for z, a, c in ((i, 2, m - δ), (j, 3, n - δ)):
                for u, v in product(U, labels[z]):
                    bind(lin, (u, z, v), ip(1, u, a, v), c)
                for u, v in diag(labels[z]):
                    bind(diag1, (z, u, v), ip(a, u, a, v), c)
            for u, v in product(labels[i], labels[j]):
                cross[i, u, j, v] = ip(2, u, 3, v)

        # substitute all aggregated entries by new variables, to avoid massive fill
        def expand(D):
            for k, (g, x) in D.items():
                if g == 1:
                    D[k] = x
                elif not any(x.values()):
                    D[k] = ZERO
                else:
                    D[k] = s.var("G", k)
                    s.eq.append(g * D[k] - x)

        expand(H)
        expand(lin)
        expand(diag1)
        names = [(0, u) for u in U] + [(i, u) for i in I for u in labels[i]]
        g = zeros(len(names))

        def put(a, b, c):
            if a not in names or b not in names:
                return
            i, j = names.index(a), names.index(b)
            g[i][j] = g[j][i] = c

        for (u, v), q in H.items():
            put((0, u), (0, v), q)
        for (u, i, v), q in lin.items():
            put((0, u), (i, v), q)
        for (i, u, j, v), q in cross.items():
            if i == j:
                if labels[i].index(u) > labels[i].index(v):
                    continue
                s.eq.append(q - cross[i, v, j, u])
                q = q + diag1[i, u, v]
            put((i, u), (j, v), q)
        for i in I:
            if s.N[i] <= 1:
                for u, v in diag(labels[i]):
                    put((i, u), (i, v), diag1[i, u, v])
            else:

                def cov(u, v):
                    return (
                        (s.N[i] - 1) * diag1[i, u, v] - cross[i, u, i, v]
                        if (i, u, v) in diag1
                        else cov(v, u)
                    )

                s.blocks.append([[cov(u, v) for v in labels[i]] for u in labels[i]])
        s.names = names
        s.M = g
        s.dia = diag1
        for row in g:

            def entry(n):
                return row[names.index(n)] if n in names else ZERO

            s.eq.append(total(entry((i, -2)) for i in I) + entry((0, 0)) - entry((0, -1)))
            for h in s.Y:
                s.eq.append(total(entry((i, (h, 1))) for i in [0] + I) - entry((0, (h, 0))))
        s.blocks.append(g)

    def partners(s):
        """For each row, append orthogonal sums of its partners by class."""
        for i in s.I[1:]:
            names = [b for b in s.names if b[0] in (0, i)]

            def gr(p, q):
                a, u = p
                b, v = q
                if a == b == i:
                    return s.dia[a, u, v] if (a, u, v) in s.dia else s.dia[a, v, u]
                return (s.N[i] if a == b == 0 else 1) * s.M[s.names.index(p)][s.names.index(q)]

            M = [[gr(p, q) for q in names] for p in names]
            n = len(M)

            def app(v, w):
                for k, row in enumerate(M):
                    row.append(v[k] if k < n else ZERO)
                M.append(v + [ZERO] * (len(M) - n) + [w])

            for (u, v), rows in s.pairs.items():
                if i not in (u, v):
                    continue
                y, z = (2, 3) if u == i else (3, 2)
                for q in rows:

                    def pair(p):
                        b, l = p
                        if l in (-1, 0):
                            return q.G(l + 1, z)
                        if l == -2:
                            return ZERO
                        g, k = l
                        a = y if b else 1
                        return total(
                            q.G((g, m, k * a), z)
                            for (h, m), idx in q.cells.items()
                            if h == g and (not b or a in idx)
                        )

                    app([pair(p) for p in names], q.t[z - 1])
            for p in [(0, 0), (i, -2)]:
                app([gr(p, q) for q in names], gr(p, p))
            # remove vectors psi,x,y
            keep = [a for a in range(len(M)) if a >= n or type(names[a][1]) != int]
            s.blocks.append(principal(M, keep))

    def columns(s):
        """Project group sums through both opposite contexts."""
        s.cols = {}
        for g in s.Y:
            s.cols[g] = {d: s.column(g, d, *q) for d, q in s.table[g].items()}
        s.linkcols()

    def column(s, g, d, c, t, w, e, h):
        """At a column use labels i for incident contributions and width+i for the rest."""
        Y = s.opp[g]
        hit = [i for i in s.I if d[i]]
        miss = [i for i in s.I if s.N[i] > d[i]]

        def var(*keys):
            return s.var("aux", g, d, *keys)

        u = hit + [i + s.width for i in miss]
        J = {(i, j): h[i][j] for i, j in product(s.I, repeat=2)}
        for i, j in diag(u):
            if j >= s.width:
                J[i, j] = J[j, i] = var("G", i, j)

        def ent(i, j):
            return J.get((i, j), ZERO)

        s.blocks.append([[ent(i, j) for j in u] for i in u])
        y = {i: total(ent(i + s.width, k) for k in hit) for i in s.I}
        for l in u:
            s.eq.append(total(ent(l, i + s.width) for i in miss) - total(ent(l, i) for i in hit))
        M = {}
        for l in u:
            i = l % s.width
            m = d[i] if l < s.width else s.N[i] - d[i]
            M[l] = z = var("M", l)
            s.pos.extend([m * c - z, 44 * z - 3 * m * c])
            if i == 0:
                s.pos.append(2 * c - 3 * z)
            else:
                s.pos.append(3 * z - (3 * m - 2) * c)
        s.eq.append(total(M.values()) - 9 * c)
        for k in (0, s.width):
            ll = [v for v in u if k <= v < k + s.width and v != k]
            m = sum(d[i] if not k else s.N[i] - d[i] for i in s.I[1:] if i + k in u)
            s.pos.append(3 * total(M[i] for i in ll) - (3 * m - 2) * c)
        b = zeros(1 + len(u))
        b[0][0] = t
        for p, l in enumerate(u, 1):
            b[0][p] = b[p][0] = w[l] if l < s.width else 2 * y[l - s.width]
            b[p][p] = M[l]
        s.blocks.append(b)
        return ent, y, M

    def linkcols(s):
        """Match the projected data and form the two-dimensional covariance tests."""

        def item(i, g, u):
            # selector of P_g X_i or K_g(i)
            if not s.inc[g][i]:
                return []
            if not u and s.inc[g][i] == 1:
                return [(s.N[i], (0, (g, 0)))]
            return [(1, (i, (g, u)))]

        def f(i):
            if not i:
                return [(1, (0, 0))]
            return [(1, (i, -2))]

        def ip(A, B):
            def g(a, b):
                return s.M[s.names.index(a)][s.names.index(b)]

            return total(i * j * g(u, v) for i, u in A for j, v in B)

        for y, G in enumerate(s.groups):
            O = s.groups[1 - y]

            def p(i):
                return sum([item(i, a, 1) for a in O], [])

            def across(fn):
                return total(fn(g, d, *v) for g in G for d, v in s.cols[g].items())

            for g in G:

                def at(fn):
                    return total(fn(d, *v) for d, v in s.cols[g].items())

                for i in s.I:
                    s.eq.append(
                        at(lambda d, a, b, m: m.get(i, ZERO) + m.get(i + s.width, ZERO)) - s.N[g] * s.t[i]
                    )
                    s.eq.append(at(lambda d, a, b, m: b[i]) - ip([(1, (0, (g, 0)))], p(i)))
                    for j in s.I:
                        s.eq.append(at(lambda d, a, b, m: d[j] * b[i]) - ip(item(j, g, 0), p(i)))
                        s.eq.append(at(lambda d, a, b, m: a(j, i + s.width)) - ip(item(j, g, 1), p(i)))
            s.blocks.append(
                [
                    [ip(p(i), p(j)) - across(lambda g, d, a, b, m: a(i + s.width, j + s.width)) for i in s.I]
                    for j in s.I
                ]
            )

            def energy(i, groups):
                return total(e[i] for g in groups for c, t, w, e, h in s.table[g].values())

            for i in s.I[1:]:
                n = s.N[i]
                if n == 1:
                    continue
                den = lcm(*range(1, n + 1))
                Ea = energy(i, G)
                Eb = energy(i, O)

                def corr(I, J):
                    return across(lambda g, d, a, b, m: a(i + I, i + J))

                aa = (n - 1) * s.t[i] - n * Ea + corr(0, 0)
                bb = n * Eb - ip(p(i), p(i))
                bp = den * bb - across(
                    lambda g, d, a, b, m: (d[i] * (den // (n - d[i])) if d[i] < n else 0)
                    * a(i + s.width, i + s.width)
                )
                ab = bb + corr(0, s.width)
                s.blocks.append([[den * aa, den * ab], [den * ab, bp]])

    def link(s):
        """Identify the fixed vectors and each one-row sum with Nested."""
        columns = {4: (1,), 5: (2,), 8: (3, 4), 9: (5,)}
        s.identify(Nested(s.N[1], s.N[2]), columns, lambda p: 1 if 2 in p else 2 if 1 in p else 3)

    def identify(s, L, columns, group):
        s.L = L
        l = s.offset = len(s.ids)
        D = L.g

        def vec(i, u, pat=()):
            if not i:
                if u == -1:
                    return [((), 1)]
                if u == 0:
                    return [((0,), 1)]
            if u == -2:
                return [((6,), 1)]
            g, k = u
            if not k:
                if g in columns:
                    return [((a,), 1) for a in columns[g] if not i or a in pat]
                if i:
                    return None
                return [((), 1)] + [((a,), -1) for a in (range(1, 3) if g == s.choices[0] else range(3, 6))]
            j = 6 if i else 0
            if g in columns:
                return [((j, a), 1) for a in columns[g]]
            return [((j, -2 - (g == s.choices[0])), 1)] + [
                ((j, a), -1) for a in (range(1, 3) if g == s.choices[0] else range(3, 6))
            ]

        def eq(u, v):
            s.eq.append(u - lift(v, l))

        def ip(g, X, Y):
            return total(a * b * g(u, v) for u, a in X for v, b in Y)

        data = {i: [] for i in s.I[1:]}
        for pat in L.patterns(0):
            i = group(pat)
            data.setdefault(i, []).append((pat, L.extra[pat]))
        for a, b in diag(range(len(s.names))):
            i, u = s.names[a]
            j, v = s.names[b]
            if i or vec(0, u) is None or vec(j, v) is None:
                continue
            X = vec(0, u)
            if not j:
                eq(s.M[a][b], ip(D, X, vec(0, v)))
            else:
                eq(s.M[a][b], total(ip(q, X, vec(j, v, pat)) for pat, q in data[j]))
        for (i, u, v), val in s.dia.items():
            if vec(i, u) is not None and vec(i, v) is not None:
                eq(val, total(ip(q, vec(i, u, p), vec(i, v, p)) for p, q in data[i]))
        s.ids.update({("sev",) + key: l + v for key, v in L.ids.items()})
        s.eq.append(lift(L.one, l) - s.one)
        s.eq.extend(lift(row, l) for row in L.eq)
        s.pos.extend(lift(row, l) for row in L.pos)
        s.blocks.extend([[lift(v, l) for v in row] for row in g] for g in L.blocks)


def variable_bound(s, key):
    if not isinstance(s, Coupled) or key[0] == "sev":
        return 9
    if key[0] == "AP":
        m, n = key[1:3]
        size = s.N[m] * (s.N[n] - int(m == n))
        if key[4] == "n":
            return s.N[key[5]] * size
        if key[4] in ["t", "c"]:
            return size
        if key[4] == "mix":
            return size * (3 if not key[5][2] else 1) * (3 if not key[6][2] else 1)
        return size * (1 if key[-2] else (3 if key[-1] else s.N[key[4]]))
    if key[0] in ("G", "aux"):
        return 64
    if key[0] in ("M", "T"):
        return 9
    raise KeyError(key)


CASES = [(k, m) for k in range(1, 6) for m in range(1, 7 - k)]
EXTENDED = {(1, 2), (1, 3), (2, 1), (2, 2), (2, 3), (3, 1), (3, 2)}


def problem(k, m):
    return (Coupled if (k, m) in EXTENDED else Nested)(k, m)


def verify(s, cert):
    c, r = residual(s, cert)
    err = sum(abs(r.get(j, 0)) * variable_bound(s, k) for k, j in s.ids.items() if j)
    if c + err >= 0:
        raise ValueError((c, err))
    return c + err


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name("nested_seven.json.gz"), "rt") as stream:
        certs = json.load(stream)
    for k, m in CASES:
        s = problem(k, m)
        result = verify(s, certs[f"{k}{m}"])
        print(f"({k},{m}) {len(s.ids)} variables, {len(s.blocks)} blocks, upper bound {result}")
