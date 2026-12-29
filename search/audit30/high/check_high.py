"""Independent exact reconstruction of the late rows of the ten-event audit.

Inputs are the wire dictionary, raw two-root Gram cells, and the final rows.
No production row builder, arithmetic routine or pair helper is called here.
Run as python high/check_high.py from the audit directory, or call check(s).
"""

from collections import Counter, defaultdict, deque
from itertools import permutations, product, combinations_with_replacement
from pathlib import Path
import sys


class L(dict):
    """Integer linear combinations, also used for vectors of formal words."""

    def inc(self, src, c=1):
        for i, a in src.items():
            self[i] = self.get(i, 0) + c * a
        return self

    def __add__(self, x):
        return L(self).inc(x)

    def __sub__(self, x):
        return L(self).inc(x, -1)

    def __rmul__(self, c):
        return L().inc(self, c)


def add(items):
    result = L()
    for x in items:
        result.inc(x)
    return result


def single(i):
    return L({i: 1})


def gram(keys, dot):
    return [[dot(i, j) for j in keys] for i in keys]


def matrix(a, *terms):
    return gram(range(len(a)), lambda i, j: L(a[i][j]).inc(add(c * M[i][j] for c, M in terms)))


def submatrix(A, keys):
    return gram(keys, lambda i, j: A[i][j])


def bil(A, x, y):
    return add((a * b) * A[i][j] for i, a in enumerate(x) if a for j, b in enumerate(y) if b)


def combo(A, vectors):
    return gram(vectors, lambda x, y: bil(A, x, y))


def arrow(H, cols):
    cols = list(cols)
    diag = gram(range(len(cols)), lambda i, j: cols[i][-1] if i == j else L())
    return [row + [v[i] for v in cols] for i, row in enumerate(H)] + [
        v[:-1] + diag[i] for i, v in enumerate(cols)
    ]


def canonical(w):
    # The outer projectors act on the root. Reversing conjugates the scalar.
    for a in "abc":
        while a + a in w:
            w = w.replace(a + a, a)
    w = w.strip("a")
    return min(w, w[::-1])


def orbit(w):
    # Real cyclic traces averaged over all context permutations.
    for a in "abc":
        while a + a in w:
            w = w.replace(a + a, a)
    if len(w) > 1 and w[0] == w[-1]:
        w = w[1:]
    return min(
        (v[k:] + v[:k]).translate(str.maketrans("abc", "".join(P)))
        for P in permutations("abc")
        for v in (w, w[::-1])
        for k in range(len(w))
    )


def derivations():
    # Test the strict ordered-path inequality by rational arithmetic.
    A = ((728, 387, 621), (387, 206, 330), (621, 330, 530))
    B = ((8, 63, 39), (63, 530, 330), (39, 330, 206))
    for T in (A, B):
        (a, b, c), (_, d, e), (_, _, f) = T
        assert (
            min(a, a * d - b * b, a * d * f + 2 * b * c * e - a * e * e - d * c * c - f * b * b) > 0
        )
    assert sum(map(sum, A)) * 8 == 736 * 45
    assert all(A[i][i] + B[i][i] == 736 for i in range(3))
    # Cross array for triples (u_i,v_i,u_i+v_i-f_i), (v_j,u_j,u_j+v_j-f_j).
    h, k, x, y = map(single, "hkxy")
    cross = ((h, x, h), (y, k, k), (h, k, h + k - x - y))
    rho = add((2 * (A[i][j] - B[i][j])) * cross[i][j] for i, j in product(range(3), repeat=2))
    assert {i: v for i, v in rho.items() if v} == {"h": 6 * 736}
    # Expand tr F(2F-3)^4 by all words. The missing reduced triangle is zero.
    cnt = Counter()
    for j, c in enumerate([81, -216, 216, -96, 16], start=1):
        for w in product("abc", repeat=j):
            cnt[orbit("".join(w))] += c
    cnt.pop("abc")
    assert cnt == Counter(a=3, ab=96, abab=-96, abac=-192, ababc=480)
    # Subtract 3*3^4 for the state. Shift D by -Q/2+3/8.
    assert 10 * cnt["a"] - 3**5 + 6 == -207


def cap(d):
    # Exact active-set maximum, no numerical search or code table.
    from fractions import Fraction as Fr

    d = sorted(d)
    ranges = [(Fr(a - 1, 9), Fr(a, 9)) for a in d] + [(Fr(0), Fr(1))]
    candidates = []
    for pattern in product((-1, 0, 1), repeat=3):
        q = [xy[k] if k >= 0 else None for xy, k in zip(ranges, pattern)]
        free = q.count(None)
        if not free:
            continue
        z = (Fr(1) - sum(x for x in q if x is not None)) / free
        q = [x if x is not None else z for x in q]
        if all(x > 0 and l <= x <= h for x, (l, h) in zip(q, ranges)):
            candidates.append(10 / sum(1 / x for x in q))
    best = max(candidates)
    if d[0] == 1:
        best = min(best, Fr(2, 5))
    return best.numerator, best.denominator


class Sample:
    """Raw pair moments in vector coordinates, without using Pair methods."""

    def __init__(self, a, key, p):
        (c, edge, n) = key
        assert (p.colours, p.edges, p.counts) == key
        self.n, self.dest, self.edge = n, c[1], bool(edge)

        def degree(i):
            return tuple(
                k[2] + k[i] + int(bool(edge) and x == c[1 - i])
                for x, k in enumerate(n)
                if x != c[i]
            )

        self.d, self.e = d, e = degree(0), degree(1)
        self.r = L(p.r)
        self.l, self.v, self.cross = L(p.g[1][1]), L(p.g[2][2]), L(p.g[1][2])
        self.g, self.cells, self.pr = p.g, p.cells, p.projections
        self.sort = tuple(sorted((d, e)))
        if self.edge:
            self.product = 2 * a.d19("half_product", self.sort)
            self.coincidence = a.d19("square", self.sort)
            self.energy = a.var("energy", n)
            return
        self.co = tuple(k[2] for k in n[1 + c[1] :])
        labels = [(self.sort, self.co)]
        if not c[1]:
            labels.append((tuple(sorted((d[::-1], e[::-1]))), self.co[::-1]))
        self.orbit = c[1], min(labels)
        self.product = 2 * a.aux("product", self.orbit)
        if not c[1]:
            self.common = n[1][2]
            self.x, self.y = [self.dot([2], self.pj(0, j)) for j in (1, 2)]
            self.h, self.k = [self.dot(self.pj(0, j), self.pj(1, 3 - j)) for j in (1, 2)]
            self.u, self.vv = [
                a.aux("norm", self.orbit, int(l > min(labels))) if k else L()
                for l, k in zip(labels, self.co)
            ]
            self.ab = a.aux("mix", self.orbit) if all(self.co) else L()
            self.hb, self.hc = [
                a.aux("path_mix", self.orbit, int(l > min(labels))) if k else L()
                for l, k in zip(labels, self.co)
            ]
            self.h2 = a.aux("path_norm", self.orbit)
            self.charge = 40 * (self.h + self.k) - 9 * self.product
        else:
            self.common = n[2][2]

    def pj(self, endpoint, context):
        return [v for (k, c, _), v in self.pr.items() if (k, c) == (endpoint, context)]

    def nb(self, context):
        return [3 + i for i, (c, t) in enumerate(self.cells) if c == context and t % 2] + (
            [2] if self.edge and context == self.dest else []
        )

    def dot(self, x, y):
        return add(self.g[i][j] for i in x for j in y)


CUR, MASS, EC, RW, INC, IP, PC, PEN = (
    "curvature",
    "adjacent_mass",
    "edge_commutator",
    "rootwords",
    "incidence",
    "incidence_projection",
    "pair_charge",
    "pencil",
)
SOURCES = {k + ".py" for k in (CUR, MASS, EC, RW, INC, IP, PC, PEN)}


class Audit:
    def __init__(self, s):
        self.ids = s.ids
        self.one = self.var("moment", (), (), ())
        assert self.one == {0: 1}
        self.queue = defaultdict(deque)
        self.count = Counter()
        self.slots = Counter()
        self.terms = Counter()
        for kind, origins in s.origins.items():
            for ix, (file, line) in enumerate(origins):
                if file not in SOURCES:
                    continue
                if file == "pencil.py" and line in (19, 21):
                    assert kind == "blocks"
                    continue
                self.queue[(file[:-3], line, kind)].append((ix, getattr(s, kind)[ix]))
        self.pairs = [Sample(self, key, p) for key, p in s.pairs.items()]
        self.same = [p for p in self.pairs if not p.dest]
        self.edges = [p for p in self.pairs if p.edge]
        self.ne = [p for p in self.pairs if p.dest and not p.edge]
        self.deg = sorted({p.d for p in self.same})
        self.half = [d for d in self.deg if d <= d[::-1]]
        # Check that every alias denotes the same full pair description up to symmetry.
        full = defaultdict(set)
        for p in self.pairs:
            k = ("edge", p.sort) if p.edge else p.orbit
            full[k].add(tuple(p.r))
        assert all(len(v) == 1 for v in full.values())
        assert len(full) == len({tuple(p.r) for p in self.pairs}) == 4924
        self.rt = {d: [p for p in self.same if p.d == d] for d in self.deg}
        self.ad = {d: [p for p in self.edges if p.d == d] for d in self.deg}
        self.root()
        self.G, self.N, self.edge = {}, {}, {}
        self.used = set()

    def var(self, *key):
        return single(self.ids[key])

    def aux(self, *key):
        return self.var("four", *key)

    def d19(self, *key):
        return self.var("d19", *key)

    def twice(self, d, i, j):
        def switch(k):
            return k + 1 if k % 2 else k - 1

        e = d[::-1]
        a = d, tuple(sorted([i, j]))
        b = e, tuple(sorted([switch(i), switch(j)]))
        return self.var("twice", *min(a, b))

    def compare(self, tag, line, kind, v):
        key = tag, line, kind
        assert self.queue[key], key
        ix, w = self.queue[key].popleft()
        self.count[tag, kind] += 1

        def at(a, b, i=-1, j=-1):
            delta = L(a).inc(b, -1)
            diff = [(k, x) for k, x in delta.items() if x]
            assert not diff, (key, ix, i, j, len(diff), diff[:8])
            self.slots[tag] += 1
            self.terms[tag] += sum(x != 0 for x in a.values())

        if kind == "blocks":
            assert len(v) == len(w), (key, ix, len(v), len(w))
            for i, (row, col) in enumerate(zip(v, w)):
                assert len(row) == len(col) == len(w)
                for j, (a, b) in enumerate(zip(row, col)):
                    at(a, b, i, j)
        else:
            at(v, w)

    def eq(self, tag, line, v):
        self.compare(tag, line, "eq", v)

    def pos(self, tag, line, v):
        self.compare(tag, line, "pos", v)

    def psd(self, tag, line, v):
        self.compare(tag, line, "blocks", v)

    def root(self):
        for name in "r t H q q2 qc w m y mm mc qm qo K U k B V X A Z".split():
            setattr(self, name, {})
        for d in self.deg:
            f = min(d, d[::-1])
            rows, edges = self.rt[d], self.ad[d]
            self.r[d] = add(p.r for p in rows)
            self.t[d] = add(p.l for p in rows)
            self.H[d] = 2 * self.d19("half_second", f)
            self.q[d] = 10 * add(p.coincidence for p in edges)
            self.w[d] = 10 * add(p.energy for p in edges)
            self.m[d] = 10 * add(p.v for p in edges)
            self.y[d] = 10 * add(p.product for p in edges)
            self.q2[d], self.qc[d] = self.aux("diag", d), self.aux("diag_mix", f)
            self.mm[d] = 64 * self.aux("mass2", d)
            self.mc[d] = 64 * self.aux("mass_mix", f)
            self.qm[d] = 8 * self.aux("qm", d, 1)
            self.qo[d] = 8 * self.aux("qm", d, 0)
            self.K[d] = self.q2[d] + 9 * add(p.u for p in rows)
            self.U[d] = self.qc[d] + 9 * add(p.ab for p in rows)
            self.k[d] = 9 * add(p.hb for p in rows)
            self.B[d] = 9 * add(p.h2 for p in rows)
            self.V[d], self.X[d] = self.aux("C", d), self.aux("X", f)
            self.A[d], self.Z[d] = [self.aux("comm_" + x, d) for x in ("uz", "uw")]
        self.defD, self.defC, self.defQ = [32 * self.aux("sum", z) for z in "DCQ"]
        self.fifth = 32 * self.aux("fifth")

    def profile(self, tag, p, u, uu):
        self.pos(tag, 46 if tag == CUR else 26, 100 * p.r - 90 * (p.l + p.v) + 81 * p.product - uu)
        self.psd(
            tag,
            47 if tag == CUR else 18,
            [[10 * p.l - 9 * p.product, u], [u, 10 * p.v - 9 * p.product]],
        )

    def curvature(self):
        seen = set()
        for p in self.same:
            if p.orbit in seen:
                continue
            seen.add(p.orbit)
            self.profile(CUR, p, p.charge, 100 * p.h2)
            for x in (p.h, p.k):
                self.pos(CUR, 49, 16 * p.r - 9 * (p.l + p.v) + 54 * x)
            M = [
                [10 * p.product, 10 * p.x, 10 * p.y, p.charge],
                [10 * p.x, 10 * p.u, 10 * p.ab, 10 * p.hb],
                [10 * p.y, 10 * p.ab, 10 * p.vv, 10 * p.hc],
                [p.charge, 10 * p.hb, 10 * p.hc, 10 * p.h2],
            ]
            self.psd(CUR, 62, submatrix(M, [j for j, n in enumerate([1, *p.co, 1]) if n]))
        self.eq(
            CUR,
            69,
            60 * add(self.k.values()) - 54 * add(self.w.values()) - 16 * self.fifth + 54 * self.one,
        )
        trace = 160 * self.fifth - 16 * self.defD - 32 * self.defC + 8 * self.defQ - 207 * self.one
        comp = add(
            100 * (self.r[d] + self.B[d]) - 180 * self.t[d] + 81 * self.H[d] for d in self.deg
        )
        self.pos(CUR, 71, 10 * trace - 3 * comp)

    def adjacent(self):
        self.eq(
            MASS,
            38,
            9 * add(p.common * p.product for p in self.same)
            + add(d[0] * self.H[d] - self.mm[d] for d in self.deg),
        )
        self.eq(MASS, 38, 10 * add(p.common * p.product for p in self.ne) - add(self.mc.values()))
        for d in self.half:
            e = d[::-1]
            r, t = self.r[d], self.t[d]
            # Monomial products indexed by the two factors, before averaging.
            tri = [
                [r, t, self.m[d], self.m[e], self.q[d], self.q[e]],
                [self.H[d], self.y[d], self.y[e], self.w[d], self.w[e]],
                [self.mm[d], self.mc[d], self.qm[d], self.qo[e]],
                [self.mm[e], self.qo[d], self.qm[e]],
                [self.q2[d], self.qc[d]],
                [self.q2[e]],
            ]
            M = gram(range(6), lambda i, j: tri[min(i, j)][abs(i - j)])
            self.psd(MASS, 61, M)

            # q*m >= t, also for the residual among the three orthogonal sectors.
            def test(left, right):
                return bil(M, left, right)

            for i in (0, 1):
                self.pos(MASS, 62, M[2 + i][4 + i] - t)
            rest = (1, 0, 0, 0, -1, -1)
            self.pos(MASS, 62, test(rest, (10, 0, -1, -1, 0, 0)) - t)
            gaps = []
            for i in range(1 if d == e else 2):
                k = d[i]
                lo = (10 * k, 0, -9 * (1 - i), -9 * i, 0, 0)
                hi = (10 - 10 * k, 0, 9 * (1 - i), 9 * i, 0, 0)
                gaps.append((lo, hi))
                self.pos(MASS, 72, test(lo, hi))
                for v in [(0, 0, 0, 0, 1 - i, i), (0, 0, 0, 0, i, 1 - i), rest]:
                    for factor in (lo, hi):
                        self.pos(MASS, 76, test(v, factor))
            second = (10 * d[1], 0, 0, -9, 0, 0)
            for gap in gaps[0]:
                self.pos(MASS, 78, test(gap, second))

    def plain(self, d, weighted=False, scale=1):
        # Basis g, u, v, z, w, sqrt(p) psi. In this routine the scale acts
        # on the state column alone.
        e = d[::-1]
        if weighted:
            r, t, qu, qv = self.t[d], self.H[d], self.w[d], self.w[e]
            zz, ww, zw = self.twice(d, 3, 3), self.twice(d, 4, 4), self.twice(d, 7, 8)
        else:
            r, t, qu, qv = self.r[d], self.t[d], self.q[d], self.q[e]
            zz, ww, zw = self.V[d], self.V[e], self.X[d]
        o = L()
        base = [
            [r, qu, qv, o, o],
            [qu, qu, o, zz, o],
            [qv, o, qv, o, ww],
            [o, zz, o, zz, zw],
            [o, o, ww, zw, ww],
        ]
        assert scale in (1, 10)
        return [[10 * x for x in row] + [scale * t] for row in base] + [
            [scale * t] * 5 + [scale * scale * t]
        ]

    def pencil(self):
        for d in self.half:
            e = d[::-1]
            a, b = cap(d)
            maps = (
                (0, 1, 0, 0, 0, 0),
                (0, 0, 1, 0, 0, 0),
                (1, -1, -1, 0, 0, 0),
                (0, 0, 0, 1, 0, 0),
                (0, 0, 0, 0, 1, 0),
                (0, 0, 0, 0, 0, 1),
            )
            M, W = [combo(self.plain(d, w, 10), maps) for w in (False, True)]
            # Convert 10 times the Gram back to the row units.
            for X in (M, W):
                for row in X:
                    for m in row:
                        for k in m:
                            assert not m[k] % 10
                            m[k] //= 10
            self.psd(PEN, 90, gram(range(6), lambda i, j: a * M[i][j] - b * W[i][j]))
            self.psd(PEN, 91, W)
            for i, z in enumerate([d, e] if d != e else [d], 3):
                border = b * self.t[d], b * self.H[d]
                self.psd(
                    PEN,
                    94,
                    [
                        [b * M[i][i], b * W[i][i], border[0]],
                        [b * W[i][i], a * W[i][i], border[1]],
                        [*border, b * (10 * self.t[d] - self.y[z[::-1]])],
                    ],
                )
        self.eq(PEN, 102, self.defC - 60 * add(self.V.values()))
        self.eq(PEN, 102, self.fifth - 30 * add(self.X.values()))

    def comm_basis(self, d):
        # Append Au and Av to the six primitive vectors, infer all other
        # columns by linear combination. The Gram has scale 10.
        e = d[::-1]
        H = self.plain(d)
        qu, qv = self.q[d], self.q[e]
        k, l, u = self.K[d], self.K[e], self.U[d]
        for j, c in enumerate([[qu, k, u, self.A[d], self.Z[d]], [qv, u, l, self.Z[e], self.A[e]]]):
            v = [10 * x for x in c] + [self.t[d]] + [10 * x for x in ([k] if not j else [u, l])]
            for row, x in zip(H, v):
                row.append(x)
            H.append(v)
        g, b, c, z, w, r, ab, ac = [tuple(int(i == j) for j in range(8)) for i in range(8)]
        U = tuple(x - y for x, y in zip(b, ab))
        V = tuple(x - y for x, y in zip(c, ac))
        h0 = tuple(x - y - t for x, y, t in zip(g, b, c))
        return H, (g, b, c, z, w, r, U, V, h0)

    def commutator(self):
        trans = (0, 1, 2, 4, 3)
        sign = (1, 1, 1, -1, -1)
        self.G = {d: gram(range(5), lambda i, j: L()) for d in self.deg}
        pairs = {(p.d, p.e): p for p in self.edges}
        assert len(pairs) == len(self.edges)
        for (d, e), p in sorted(pairs.items()):
            # The names on symmetric edge types use the first representative
            # of the two-element orbit on unordered index pairs.
            if d > e:
                continue

            def entry(i, j):
                i, j = sorted([i, j])
                if j < 2:
                    return [100 * p.coincidence, 10 * p.cross, p.product][i + j]
                k, l = sorted([trans[i], trans[j]])
                if d == e and (k, l) < (i, j):
                    return (sign[i] * sign[j]) * entry(k, l)
                return 10 * self.aux("edge_comm", d, e, i, j)

            A = gram(range(5), entry)
            self.psd(EC, 68, A)
            self.edge[d, e] = A
            self.G[d] = matrix(self.G[d], (1, A))
            if d != e:
                F = gram(range(5), lambda i, j: (sign[i] * sign[j]) * A[trans[i]][trans[j]])
                self.G[e] = matrix(self.G[e], (1, F))

        for d in self.deg:
            H, (g, u, v, z, w, r, U, V, h0) = self.comm_basis(d)
            e = d[::-1]
            G = self.G[d]
            self.eq(
                EC,
                82,
                40 * (self.A[d] + self.Z[d]) - 10 * self.k[d] + 9 * self.w[d] - 9 * self.t[d],
            )
            for i, x in enumerate((U, V, z), 2):
                self.eq(EC, 83, G[0][i] - bil(H, u, x))
            if d in self.half:
                M = combo(H, (h0, r, U, V, z, w))
                for x, T in [(d, (None, 1, 2, 3, 4, None)), (e, (None, 1, 3, 2, None, 4))]:
                    for i, k in enumerate(T):
                        for j, l in enumerate(T):
                            if k is not None and l is not None:
                                M[i][j].inc(self.G[x][k][l], -1)
                self.psd(EC, 107, M)
            # On the B complement of the neighbours, w is unchanged. The state
            # column is wholly in B. Subtract the removed neighbour component.
            sub = combo(H, (w, r, U, V, z))

            def left(i, j):
                if not min(i, j):
                    return sub[i][j]
                if min(i, j) == 1:
                    return sub[i][j] - G[i][j]
                return 10 * self.aux("nonedge_comm", d, *sorted([i, j]))

            N = self.N[d] = gram(range(5), left)
            self.psd(EC, 120, N)
            X = (g, v, U, V, z)

            def outside(i, j):
                i, j = sorted((i, j))
                val = bil(H, X[i], X[j])
                if i < 2:
                    return val - bil(H, (u, w)[i], X[j])
                return val - N[i][j] - G[i][j]

            self.psd(EC, 134, gram(range(5), outside))
        for line, tab in [(84, self.A), (85, self.Z)]:
            self.eq(EC, line, 10 * (add(tab.values()) - add(self.X.values())))
        for i in range(3):
            self.eq(EC, 139, add(m[i][3] + m[i][4] - m[i][0] for m in self.N.values()))
        self.eq(
            EC,
            140,
            add(m[3][3] - bil(m, (1, 0, 0, 0, -1), (1, 0, 0, 0, -1)) for m in self.N.values()),
        )

    def pair_charge(self):
        for p in self.edges:
            if p.d > p.e:
                continue
            M = self.edge[p.d, p.e]
            path = (1, -9, -4, -4, 4)
            self.profile(PC, p, bil(M, (0, 1, 0, 0, 0), path), bil(M, path, path))
        for d in self.deg:
            e = d[::-1]
            # For each of 1, p_i, ||u||², ||v||² sum the diagonal deficit
            # over neighbours in B, then use subtraction for the nonedges.
            all4 = [100 * self.r[d], 10 * self.t[d], 100 * self.q[d], 100 * self.q[e]]
            mass = [self.m[d], self.y[d], self.qm[d], self.qo[e]]
            part = [d[0] * x - y * m for x, m, y in zip(all4, mass, [90, 9, 90, 90])]
            for edge, M, z in (
                (True, self.G[d], part),
                (False, self.N[d], [x - y for x, y in zip(all4, part)]),
            ):
                # Evaluate <S g_j,g>, <S g_j,u> and <S g_j,v>, using
                # y=0 off the edges and w=0 on the edges.
                y, w = int(edge), int(not edge)
                cols = [(y + 2 * w, -3, 0, 0, 0), (y, -3, -2, 0, 2), (3 * w, -3, 0, -2, 0)]
                cols[0] = tuple(x - y - z for x, y, z in zip(*cols))
                b = combo(M, cols)
                diag = [z[0] - z[2] - z[3], z[2], z[3]]

                def slack(i, j):
                    state = 1 if bool(i) == bool(j) else -1
                    return (diag[i] if i == j else L()) - state * z[1] - 10 * b[i][j]

                self.psd(PC, 50, gram(range(3), slack))

    def word(self, d, w):
        w = canonical(w)
        rev = w.translate(str.maketrans("bc", "cb"))
        d, w = min((d, w), (d[::-1], canonical(rev)))
        self.used.add(w)
        e = d[::-1]
        known = {
            "": self.r[d],
            "b": self.q[d],
            "c": self.q[e],
            "bc": L(),
            "bab": self.K[d],
            "cac": self.K[e],
            "bac": self.U[d],
            "bcb": self.V[d],
            "cbc": self.V[e],
            "bcbc": self.X[d],
        }
        return known[w] if w in known else self.aux("word", d, w)

    def gram_word(self, d, x, y):
        return add(
            (a * b) * self.word(d, u[::-1] + v)
            for u, a in x.items()
            for v, b in y.items()
            if a and b
        )

    def rootwords(self):
        W = [
            v
            for k in range(4)
            for w in product("abc", repeat=k)
            if not (v := "".join(w)).endswith("a") and all(x != y for x, y in zip(v, v[1:]))
        ]
        W.sort(key=lambda x: (len(x), x[::-1]))
        assert len(W) == 15
        for d in self.half:
            t = self.t[d]

            def dot(x, y):
                return self.word(d, x[::-1] + y)

            def shifted(w):
                return 2 * add(single(a + w) for a in "abc") - 3 * single(w)

            def sq(x, y):
                return self.gram_word(d, shifted(x), shifted(y))

            def bound(x, y):
                spectral = 41 * dot(x, y) - 20 * add(dot(a + x, y) for a in "abc")
                return 10 * spectral + 19 * t

            self.psd(RW, 136, gram(W, lambda x, y: 10 * dot(x, y) - t))
            self.psd(RW, 136, gram(W[:7], bound))
            for a in "abc":
                span = [x for x in W[:7] if (x or "a")[0] == a]
                self.psd(RW, 136, gram(span, lambda x, y: 10 * (dot(x, y) - sq(x, y)) + 8 * t))
            for a, h in zip("bc", (d, d[::-1])):
                z = "bc" if a == "b" else "cb"
                n = h[0]
                u = n * self.q[h] - sq(a, a)
                if n == 1:
                    self.eq(RW, 161, -1 * u)
                else:
                    self.pos(RW, 163, u)
                self.pos(RW, 164, (10 - n) * dot(z, z) - sq(z, z))
                self.pos(RW, 167, 10 * u - 9 * self.qm[h] + 9 * t)
                self.eq(
                    RW, 169, 10 * (sq("", "a" + a) - self.q[h] - self.k[h]) + 9 * (self.w[h] - t)
                )
            self.psd(RW, 136, gram("bc", lambda x, y: sum(d) * dot(x, y) - sq(x, y)))
            t2 = sq("", "") + 4 * (sq("", "abc") + sq("", "acb"))
            comp = 100 * (self.B[d] + self.r[d]) - 180 * t + 81 * self.H[d]
            self.eq(RW, 176, 100 * t2 - 810 * t - comp)
        classes = {}
        for w in sorted(self.used):
            label = orbit("a" + w)
            val = add(self.word(d, w) for d in self.deg)
            row = val - classes.setdefault(label, val)
            if any(row.values()):
                self.eq(RW, 195, row)
        for d in self.half:
            groups = {}
            for p in self.rt[d]:
                key = (tuple(min(2, k) for k in p.co), p.n[1][0] == 0, p.n[2][0] == 0)
                V = groups.setdefault(key, [L() for _ in range(5)])
                for x, y in zip(V, (p.x, p.y, p.h, p.k, p.product)):
                    x.inc(y, 9)
            # Projection onto A with the g_i direction removed.
            names = ("b", "c", "cb", "bc")

            def other(i, j):
                diag = [self.q2[d], self.qc[d], self.q2[d[::-1]]]
                xx = self.word(d, names[i][::-1] + "a" + names[j])
                return xx - diag[i + j] if max(i, j) < 2 else xx

            self.psd(RW, 219, arrow(gram(range(4), other), groups.values()))
        for d in self.deg:
            for i, (tab, z) in enumerate([(self.A, "cb"), (self.Z, "bc")], 224):
                self.eq(RW, i, 10 * (tab[d] - self.word(d, "ba" + z)))
            X = {2: single("b") - single("ab"), 3: single("c") - single("ac"), 4: single("cb")}
            for i, j in combinations_with_replacement(X, 2):
                v = L({"b" + w: c for w, c in X[j].items()})
                self.eq(
                    RW, 238, self.G[d][i][j] + self.N[d][i][j] - 10 * self.gram_word(d, X[i], v)
                )

    def incidence(self):
        D = add(d[0] * self.t[d] for d in self.deg)
        B = add(d[0] * self.w[d] for d in self.deg) + 9 * add(p.common * p.x for p in self.same)
        C = add(d[0] * self.w[d[::-1]] for d in self.deg) + 9 * add(
            p.common * p.y for p in self.same
        )
        a = 10 * add(p.common * p.dot([2], p.pj(0, 2)) for p in self.ne)
        b = add(p.common * p.product for p in self.ne)
        c = add((p.common**2) * p.product for p in self.ne)
        e = add(self.twice(d, 5, 6) for d in self.deg)
        order = dict.fromkeys(d for pair in self.edge for d in pair)
        for d in order:
            self.eq(INC, 55, self.G[d][1][4] - self.twice(d, 1, 3))
            val = 10 * self.r[d] - 9 * self.t[d]
            val.inc(add(100 * p.r - 90 * (p.l + p.v) + 81 * p.product for p in self.ad[d]), -1)
            row = (4, -9, -4, -4, 4)
            self.pos(INC, 58, val - bil(self.N[d], row, row))
        N = gram(range(5), lambda i, j: add(M[i][j] for M in self.N.values()))
        N4 = combo(N, [(1, 0, 0, 0, 0), (0, 1, 0, 0, 0), (0, 0, 1, 0, 0), (0, 0, 0, 1, 1)])
        self.psd(INC, 64, arrow(N4, [[a, b, -1 * e, a, c]]))
        u = add(M[1][2] for M in self.G.values())
        v = add(M[1][3] for M in self.G.values())
        for sign in [1, -1]:
            x = D - B - sign * a
            y = 3 * (u + sign * v)
            z = 10 * add(self.q[d] - self.K[d] - sign * self.U[d] for d in self.deg)
            self.psd(INC, 72, [[x, y], [y, z]])
        pp = add(self.H.values())
        h = 40 * add(self.w.values()) - 10 * self.one - 3 * pp
        z = 40 * (u + v)
        self.psd(
            INC,
            79,
            [
                [20 * (D - B - a), L(), z],
                [L(), 10 * self.one - pp, h],
                [z, h, 10 * self.one - 9 * pp],
            ],
        )
        self.projected(D, B, C, a, b, c, e, N)

    def nine(self, d):
        # Reconstruct the primitive f_i data and the other A partners.
        T = gram(range(9), lambda i, j: L())
        groups = {}
        for p in self.rt[d]:
            X = ([1], p.nb(1), p.nb(2), p.pj(0, 1), p.pj(0, 2))
            key = tuple(min(2, n) for n in p.co) + (p.e,)
            group = groups.setdefault(key, [L() for _ in range(10)])
            for i, left in enumerate(X):
                for j, right in enumerate(X):
                    T[i][j].inc(p.dot(left, right))
                group[i].inc(p.dot(left, [2]), 9)
                if i:
                    group[i + 4].inc(p.dot(left, p.pj(1, 2 if i % 2 else 1)), 9)
            group[-1].inc(p.v, 9)
        for i in range(1, 5):
            for j in range(1, 5):
                if i % 2 == j % 2:
                    if i == j and i < 3:
                        h = d if i == 1 else d[::-1]
                        x = 10 * add(p.dot(p.nb(1), p.pj(1, 2)) for p in self.ad[h])
                    else:
                        x = self.twice(d, i, j)
                    T[i][j + 4] = T[j + 4][i] = T[i + 4][j + 4] = x
                else:
                    T[i + 4][j + 4] = self.twice(d, i + 4, j + 4)
        return T, groups.values()

    def projected(self, D, B, C, a, b, c, e, N):
        req = (
            10 * D
            - 9 * add(d[0] * self.H[d] for d in self.deg)
            + 9 * add(p.common * p.charge for p in self.same if p.common)
        )
        joins = [L(), L()]
        sums = [L() for _ in range(5)]
        for d in self.half:
            e2 = d[::-1]
            capnum, capden = cap(d)
            T, columns = self.nine(d)

            def psi(i, j):
                # State overlaps equal to p except for incidence vectors.
                values = {1: d, 2: e2, 5: d, 6: e2}
                modes = sorted([k for k in (i, j) if k in values])
                if not modes:
                    return self.H[d]
                z = values[modes[0]]
                if len(modes) == 1:
                    return 10 * self.G[z][1][1]
                if (modes[0] - modes[1]) % 2 == 0:
                    return self.mm[z]
                return self.mc[d]

            P = gram(range(9), psi)

            def av(i, j):
                i, j = sorted([i, j])
                if not i:
                    return T[i][j]
                if i <= 2 and j in [3, 4]:
                    h = d if i == 1 else e2
                    return T[i][j] - self.G[h][1][2 + (j - i) % 2]
                if d == e2:
                    rev = tuple(sorted(k + 1 if k % 2 else k - 1 for k in (i, j)))
                    i, j = min((i, j), rev)
                return 10 * self.aux("incA", d, i, j)

            A = gram(range(9), av)
            self.psd(IP, 102, arrow(A, columns))
            off = gram(range(9), lambda i, j: 10 * A[i][j] - P[i][j])
            comp = matrix(T, (-1, A))
            self.psd(IP, 103, off)
            self.psd(IP, 104, submatrix(comp, range(1, 9)))

            def signed(i, j):
                # Expand Sx=2Ax+2x'-x-3Jx. Collapse A²=A and JX=J.
                vals = [(i, -1), (i + 4, 2)]
                others = [(j, -1), (j + 4, 2)]
                v = add(x * y * T[l][r] for l, x in vals for r, y in others)
                for l, x in vals:
                    v.inc(A[l][j], 2 * x)
                for r, y in others:
                    v.inc(A[i][r], 2 * y)
                v.inc(A[i][j], 4)
                return 10 * v - 9 * P[i][j]

            choices = [(1, d)] if d == e2 else [(1, d), (2, e2)]
            for i, h in choices:
                order = (i, i + 2)
                self.psd(IP, 124, gram(order, lambda l, j: 10 * T[l][j] - P[l][j] - signed(l, j)))
                n = h[0]

                def traced(l, j):
                    if l == j == i + 2:
                        capq = 10 * n * self.q[h] - 9 * self.qm[h]
                        return capnum * capq - capden * signed(l, j)
                    return capden * (10 * n * T[l][j] - 9 * P[l][j] - signed(l, j))

                self.psd(IP, 130, gram(order, traced))
                self.pos(
                    IP,
                    131,
                    (100 * (1 - n)) * self.r[h]
                    + (10 * (8 + n)) * T[i][i]
                    - 9 * P[i][i]
                    - signed(i, i),
                )
                # Global identities after a context rotation.
                j = 3 - i
                joins[0].inc(A[i + 2][i + 4]).inc(A[i][j + 6], -1)
                joins[1].inc(A[i + 2][j + 4]).inc(T[j + 4][i + 6], -1)
                for x, y in zip(sums, (A[i][i], A[1][2], T[i][i + 4], signed(i, i), signed(1, 2))):
                    x.inc(y)
            words = {0: "", 3: "b", 4: "c", 7: "cb", 8: "bc"}

            def back(i, j):
                return self.word(d, words[i][::-1] + "a" + words[j])

            self.psd(
                IP,
                145,
                gram(
                    words, lambda i, j: capnum * (10 * back(i, j) - self.t[d]) - capden * off[i][j]
                ),
            )
            self.psd(
                IP,
                145,
                gram(
                    [i for i in words if i],
                    lambda i, j: (
                        capnum * (self.word(d, words[i][::-1] + words[j]) - back(i, j))
                        - capden * comp[i][j]
                    ),
                ),
            )
        for row in joins:
            self.eq(IP, 48, row)
        for x, y in zip(sums, (B, a, C, req)):
            self.eq(IP, 49, x - y)
        z = sums[-1] - 40 * e + 90 * b
        self.psd(
            IP,
            54,
            arrow(
                gram(range(5), lambda i, j: 80 * N[i][j]),
                [[80 * a, 80 * b, -80 * e, 80 * a - z, z, 80 * c]],
            ),
        )

    def run(self):
        self.curvature()
        self.adjacent()
        self.pencil()
        self.commutator()
        self.rootwords()
        self.pair_charge()
        self.incidence()
        missing = {k: len(rows) for k, rows in self.queue.items() if rows}
        assert not missing, missing
        print("Module                   eq     pos  blocks  entries   nonzero coefficients")
        for file in sorted(SOURCES):
            tag = file[:-3]
            print(
                f"{tag:22} {self.count[tag, 'eq']:4} {self.count[tag, 'pos']:7}"
                f" {self.count[tag, 'blocks']:6} {self.slots[tag]:8} {self.terms[tag]:16}"
            )
        print(
            "Matched",
            sum(self.count.values()),
            "rows and matrices,",
            sum(self.slots.values()),
            "scalar entries,",
            sum(self.terms.values()),
            "nonzero coefficients.",
        )


def check(s):
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    derivations()
    Audit(s).run()


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from audit_model import build

    check(build("leaf"))
