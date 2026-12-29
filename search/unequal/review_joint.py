"""Exact complex identity control for the (10,10,11) joint model.

The formal Hermitian space is indefinite. This is a test of the algebra,
including complex conjugation and degree restrictions, never of feasibility.
"""

from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd, lcm

import joint_density
import joint_incidence
import joint_residual
import joint_scatter
import joint_spectral
import joint_swapped
from joint_screen import screened
from unequal import build

# A single fixed maximal support. A_i, B_i and C_i have offsets 0,10,20.
A, B, C = frozenset(range(10)), frozenset(range(10, 20)), frozenset(range(20, 31))
N = [set() for _ in range(31)]


def link(i, j):
    N[i].add(j)
    N[j].add(i)


for i, k in enumerate([5, 4, 4] + [3] * 7):
    for j in range(k):
        link(i, 10 + (i + j) % 10)
for h, (k, l) in enumerate([(4, 4)] * 6 + [(3, 5), (4, 3), (3, 4), (4, 4), (5, 3)]):
    for j in range(k):
        link(20 + h, (h + j + 1) % 10)
    for j in range(l):
        link(20 + h, 10 + (h - j) % 10)

contexts = (A, B, C)
orders = defaultdict(list)
for a, b, c in permutations(contexts):
    orders[len(a), len(b), len(c)].append((a, b, c))
    for i in a:
        assert 3 <= len(N[i] & b) <= 5
        for j in b:
            assert (i in N[j]) != bool(N[i] & N[j])
        for j in a - {i}:
            assert (N[i] ^ N[j]) & b

# Integral Gram entries in units of 1/100. The state is indexed by 31.
mass = (
    [10, 11, 9, 10, 11, 9, 10, 10, 10, 10]
    + [11, 10, 10, 9, 10, 10, 11, 9, 10, 10]
    + [9] * 10
    + [10, 100]
)
p = [Q(t, 100) for t in mass]
G = [[(0, 0)] * 32 for _ in range(32)]
for i, t in enumerate(mass):
    G[i][i] = G[i][31] = G[31][i] = (t, 0)


def flow(a, b):
    # The imaginary parts are circulations. Complete prescribed entries
    # off a spanning tree by solving the row and column sums from leaves.
    tree, pending = {min(a): None}, [min(a)]
    for i in pending:
        for j in sorted((N[i] & (a | b)) - tree.keys()):
            tree[j] = i
            pending.append(j)
    assert tree.keys() == a | b
    remainder = {i: list(G[i][i]) for i in tree}

    def put(i, j, r, u):
        if i in b:
            i, j = j, i
        G[i][j], G[j][i] = (r, u), (r, -u)
        for k in (i, j):
            remainder[k][0] -= r
            remainder[k][1] -= u

    for i in a:
        for j in N[i] & b:
            if tree[i] != j and tree[j] != i:
                if (i, j) == (1, 11):
                    put(i, j, 0, 0)
                elif (i, j) == (1, 12):
                    put(i, j, 14, -2)
                else:
                    put(i, j, 1 + (i + 3 * j) % 4, (7 * i + 2 * j) % 5 - 2)
    for i in pending[:0:-1]:
        put(i, tree[i], *remainder[i])
    assert not any(map(any, remainder.values()))


for a, b in combinations(contexts, 2):
    flow(a, b)
for a in contexts:
    for i in range(32):
        assert tuple(map(sum, zip(*(G[i][j] for j in a)))) == G[i][31]
assert any(r * r + u * u > mass[i] * mass[j] for i in range(31) for j in N[i] for r, u in [G[i][j]])
assert any(G[i][j] == (0, 0) for i in range(31) for j in N[i])
assert any(G[i][j][1] for i in range(31) for j in N[i])


# Gaussian rational vector sums. Share one integer denominator across a vector.
class Vec(tuple):
    def __new__(cls, data=(), den=1):
        nums = tuple(sorted((i, r, u) for i, r, u in data if r or u))
        g = gcd(den, *(c for _, r, u in nums for c in (r, u)))
        return super().__new__(cls, (tuple((i, r // g, u // g) for i, r, u in nums), den // g))

    def scale(self, k=1, l=1):
        return Vec(((i, k * r, k * u) for i, r, u in self[0]), self[1] * l)

    def __add__(self, other):
        den = lcm(self[1], other[1])
        out = {}
        for v in (self, other):
            t = den // v[1]
            for i, r, u in v[0]:
                x, y = out.get(i, (0, 0))
                out[i] = (x + t * r, y + t * u)
        return Vec(((i, *z) for i, z in out.items()), den)

    def __sub__(self, other):
        return self + other.scale(-1)


@lru_cache(32768)
def at(i, v):
    """Numerator of <f_i,v>, denominator 100*v[1]."""
    x = y = 0
    for j, r, u in v[0]:
        a, b = G[i][j]
        x += a * r - b * u
        y += a * u + b * r
    return x, y


@lru_cache(16384)
def dot(a, b):
    x = y = 0
    for i, r, u in a[0]:
        v, w = at(i, b)
        x += r * v + u * w
        y += r * w - u * v
    d = 100 * a[1] * b[1]
    return Q(x, d), Q(y, d)


def ip(a, b):
    return dot(a, b)[0]


def mul(z, w):
    """Real part of the Hermitian product of two Gaussian scalars."""
    return z[0] * w[0] + z[1] * w[1]


def sq(z):
    return mul(z, z)


def P(side, v):
    d = lcm(*(mass[i] for i in side))
    return Vec(
        ((i, (d // mass[i]) * r, (d // mass[i]) * u) for i in side for r, u in [at(i, v)]), d * v[1]
    )


def sumf(side):
    return Vec((i, 1, 0) for i in side)


f = [sumf([i]) for i in range(32)]
psi = f[31]
S = [sum((P(a, x).scale(2) for a in contexts), Vec()) - x.scale(3) - P([31], x).scale(3) for x in f]


def z(i, j):
    return sq(dot(f[i], f[j])) / (p[i] * p[j])


def degree(i, b, c):
    return len(N[i] & b), len(N[i] & c)


def clip(d):
    return tuple(min(4, t) for t in d)


def records():
    roots, pairs = defaultdict(list), defaultdict(list)
    for o, physical in orders.items():
        for a, b, c in physical:
            for i in a:
                roots[o, degree(i, b, c)].append((a, b, c, i))
                for j in (a | b) - {i}:
                    counts, cells = [], {}
                    for k, u in enumerate((a, b, c)):
                        counts.append([])
                        for mask in [1, 2, 3]:
                            ys = {
                                y
                                for y in u - {i, j}
                                if (int(i in N[y]) + 2 * int(j in N[y])) == mask
                            }
                            counts[-1].append(len(ys))
                            if ys:
                                cells[k, mask] = ys
                    key = (o, int(j in b), i in N[j], tuple(map(tuple, counts)))
                    pairs[key].append((a, b, c, i, j, cells))
    assert pairs.keys() <= screened(3, 5)
    return roots, pairs


class Check:
    """Feed individual coordinates. Verify any shared or derived expression."""

    def __init__(self):
        self.roots, self.pairs = records()
        self.s = build((10, 10, 11), self.pairs, twice=True, star=True)
        self.names = {i: k for k, i in self.s.ids.items()}
        self.values = {0: Q(1)}
        self.tests = defaultdict(int)
        self.start = 0

    def val(self, form):
        return sum((c * self.values[i] for i, c in form.items() if c), Q(0))

    def put(self, form, x):
        if len(form) == 1:
            ((i, k),) = form.items()
            if k and i not in self.values:
                self.values[i] = Q(x, k)
                return
        self.check("shared", form, x)

    def check(self, tag, form, x):
        got = self.val(form)
        assert got == x, (tag, [(self.names.get(i, i), k) for i, k in form.items()][:10], got, x)
        self.tests[tag] += 1

    def equations(self, kind):
        for row in self.s.eq[self.start :]:
            self.check("eq " + kind, row, 0)
        self.start = len(self.s.eq)

    def run(self):
        s = self.s
        end = len(s.eq)
        joint_density.apply(s)
        joint_spectral.apply(s)
        joint_incidence.apply(s)
        joint_swapped.apply(s)
        self.residual = joint_residual.apply(s)
        self.scatter = joint_scatter.apply(s, flow=True, z=True)
        self.names = {i: k for k, i in s.ids.items()}
        self.moments()
        self.feed_pair()
        self.feed_root()
        self.feed_paths()
        assert self.values.keys() == self.names.keys() == set(s.ids.values())
        for row in s.eq[:end]:
            self.check("eq base", row, 0)
        self.start = end
        self.equations("core")

    def moments(self):
        # Direct injections of up to four labels in the one fixture graph.
        for colours in {k[1] for k in self.s.ids if k[0] == "moment"}:
            pairs = list(combinations(range(len(colours)), 2))
            scale = 0
            accum = defaultdict(int)
            for sides in ((A, B, C), (B, A, C)):
                for vertices in product(*(sides[k] for k in colours)):
                    if len(set(vertices)) < len(vertices):
                        continue
                    scale += 1
                    e = tuple((i, j) for i, j in pairs if vertices[i] in N[vertices[j]])
                    accum[e, ()] += 10
                    for i, x in enumerate(vertices):
                        accum[e, (i,)] += mass[x]
                    for i, j in e:
                        accum[e, (i, j)] += G[vertices[i]][vertices[j]][0]
            for key in self.s.ids:
                if key[:2] == ("moment", colours):
                    self.put(self.s.var(*key), Q(accum[key[2:]], 10 * scale))

    def feed_pair(self):
        for (o, side, edge, n), facts in self.pairs.items():
            a, b, _c = o
            samples = len(orders[o]) * a * (b if side else a - 1)
            view = self.s.views[o]
            row = view.pairs[(0, side), ((0, 1),) if edge else (), n]
            t = row.degree()
            h = row.degree(1)
            numer = defaultdict(Q)
            for A, B, C, i, j, cells in facts:
                assert t == degree(i, B, C)
                assert h == degree(j, A if side else B, C)
                cols = [psi, f[i], f[j]] + [sumf(cells[k]) for k in row.cells]
                request = {k: (r, y, m) for (r, y, m), k in row.projections.items()}
                for k in range(len(cols), len(row.g)):
                    r, y, m = request[k]
                    cols.append(P(cells[y, m], f[(i, j)[r]]))
                for k, u in enumerate(cols):
                    for l, v in enumerate(cols[: k + 1]):
                        numer[k, l] += 10 * ip(u, v)
                ij = p[i] * p[j]
                numer["product"] += 100 * ij
                if edge:
                    w = z(i, j)
                    numer["square"] += w
                    numer["energy"] += 10 * p[i] * w
                    numer["t2"] += 100 * p[i] ** 2
                    numer["fourth"] += w * w
                    numer["X2"] += 100 * sq(dot(f[i], f[j]))
                    for h1, r in enumerate(incidence(A, B, C, i, j, True)):
                        for h2, x in enumerate(r):
                            numer["inc", h1, h2] += 100 * x
                else:
                    u = dot(f[i], P(C if side else B, f[j]))
                    numer["norm"] += sq(u) / ij
                    if not side:
                        v = dot(f[i], P(C, f[j]))
                        w = dot(S[i], S[j])
                        numer["norm_other"] += sq(v) / ij
                        numer["mix"] += mul(u, v) / ij
                        numer["path_mix"] += mul(u, w) / ij
                        numer["path_mix_other"] += mul(v, w) / ij
                        numer["path_norm"] += sq(w) / ij
            self.put(row.r, Q(len(facts), samples))
            for ix, value in numer.items():
                target = value / samples
                if isinstance(ix, tuple) and len(ix) == 2:
                    u, v = ix
                    self.put(row.g[u][v], target)
                    self.check("pair", row.g[v][u], target)
                elif isinstance(ix, tuple):
                    _, u, v = ix
                    self.put(self.s.incidence_edges[o, t, h][u][v], target)
                elif ix == "energy":
                    self.put(view.energy[n], target)
                elif ix == "t2":
                    self.put(self.s.var("wedge_second", o, t, h), target)
                elif ix in ("fourth", "X2"):
                    name = "path_edge" if ix == "X2" else "wedge_fourth"
                    self.put(self.s.var(name, joint_density.key(view, row)), target)
                else:
                    self.put(joint_spectral.pair(self.s, o, row, ix), target)

    def feed_root(self):
        pending = []
        for (o, d), observations in self.roots.items():
            n = len(orders[o]) * o[0]
            vals = defaultdict(Q)
            table = self.s.incidence_parts[o, d]
            for A, B, C, i in observations:
                x = f[i]
                S1, S2 = N[i] & B, N[i] & C
                r, t = sumf(S1), sumf(S2)
                u, v = P(B, x), P(C, x)
                q, z0 = ip(u, u) / p[i], ip(v, v) / p[i]
                m, l = 10 * ip(r, r), 10 * ip(t, t)
                w = 10 * p[i]
                path = K = Q(0)
                for j in A - {i}:
                    h = dot(S[i], S[j])
                    path += sq(h) / (p[i] * p[j])
                    K += mul(dot(u, f[j]), h) / (p[i] * p[j])
                data = {
                    "r": 1,
                    "t": w,
                    "q": q,
                    "w": q * w,
                    "m": m,
                    "y": w * m,
                    "K": ip(P(A, u), u) / p[i],
                    "U": ip(P(A, u), v) / p[i],
                    "C": ip(P(C, u), u) / p[i],
                    "diag": q * q,
                    "diag_mix": q * z0,
                    "X": ip(P(C, u), P(B, v)) / p[i],
                    "k": K,
                    "B": path,
                    "qm": q * m,
                    "qm_other": q * l,
                    "mass2": m * m,
                    "mass_mix": m * l,
                    "second": w * w,
                }
                for key, val in data.items():
                    vals[key] += val
                cols = [x, r, t, u, v, P(C, r), P(B, t), P(C, u), P(B, v)]
                for k, vert in enumerate((cols, [P(A, y) for y in cols])):
                    for j, y in enumerate(vert):
                        for l0, v0 in enumerate(vert):
                            vals["inc", k, j, l0] += 100 * ip(y, v0)
                for j in B - S1:
                    for k, row in enumerate(incidence(A, B, C, i, j, False)):
                        for l0, cell in enumerate(row):
                            vals["nonedge", k, l0] += 100 * cell
                Z1, Z2 = defaultdict(Q), defaultdict(Q)
                for side, other, Y in ((S1, C, Z1), (S2, B, Z2)):
                    for j in side:
                        a, b = degree(j, A, other)
                        Y[2 if a == b == 3 else 3 if a == 3 else 4] += z(i, j)
                for lab in (2, 3, 4):
                    for key in (2, 3, 4):
                        vals["same", lab, key] += Z1[lab] * Z1[key]
                        vals["both", lab, key] += Z1[lab] * Z2[key]
            for key, val in vals.items():
                target = val / n
                if isinstance(key, str):
                    self.put(joint_spectral.root(self.s, o, d, key), target)
                elif key[0] == "inc":
                    _, k, i, j = key
                    if k == 0 or len(table[k][i][j]) == 1:
                        self.put(table[k][i][j], target)
                    else:
                        self.check("incidence", table[k][i][j], target)
                elif key[0] == "nonedge":
                    _, i, j = key
                    pending.append((self.s.incidence_N[o, d][i][j], target))
                else:
                    _, i, j = key
                    name = (
                        ("wedge_same", o, d, *sorted((i, j)))
                        if key[0] == "same"
                        else (
                            "wedge_cross",
                            *min((o, d, i, j), ((o[0], o[2], o[1]), d[::-1], j, i)),
                        )
                    )
                    if name in self.s.ids:
                        self.put(self.s.var(*name), target)
        for key in self.s.ids:
            if key[:2] == ("spectral", "word"):
                _, _, o, d, word = key
                x = Q(0)
                for *physical, i in self.roots[o, d]:
                    v = f[i]
                    for letter in reversed(word):
                        v = P(physical["abc".index(letter)], v)
                    x += ip(f[i], v) / p[i]
                self.put(self.s.var(*key), x / (len(orders[o]) * o[0]))
        for form, y in pending:
            self.put(form, y)

    def feed_paths(self):
        swap, scatter, trace, cov = defaultdict(Q), defaultdict(Q), defaultdict(Q), defaultdict(Q)
        for o, physical in orders.items():
            a, b, c = o
            scale = Q(1, a * len(physical))
            for A, B, C in physical:
                for i in A:
                    Si = N[i] & B
                    d = clip(degree(i, B, C))
                    for j in B:
                        trace[o, d, j in Si] += 10 * ip(P(A, f[j]), f[j]) * scale
                    for j in (A | C) - {i}:
                        side = int(j in C)
                        r = (a, c, b) if side else o
                        h = degree(j, B, C) if not side else (0, len(N[j] & B))
                        common = N[j] & Si
                        lengths = (len(common),) if side else (len(common), len(N[j] & N[i] & C))
                        k = (h, lengths, d[::-1] if side else d)
                        norm = P([j], sumf(Si))
                        v = scale / (c if side else a - 1)
                        if common:
                            swap[r, side, k, "norm"] += 10 * ip(norm, norm) * v
                        if not side and min(lengths):
                            other = P([j], sumf(N[i] & C))
                            swap[r, side, k, "mix"] += 10 * ip(norm, other) * v
                        if j in N[i]:
                            continue
                        for hit, L in ((True, common), (False, (N[j] & B) - Si)):
                            if not L:
                                continue
                            x = P([j], sumf(L))
                            values = {
                                "E": sum(10 * p[w] * z(w, j) for w in L),
                                "Z": sum(z(w, j) for w in L),
                                "w": 10 * ip(P(L, f[j]), f[j]),
                                "norm": 10 * ip(x, x),
                                "r": 1,
                                "t": 10 * p[j],
                                "mass": sum(10 * p[w] for w in L),
                            }
                            for name, val in values.items():
                                scatter[o, side, k, hit, name] += val * v
                    if b <= c:
                        for y in Si:
                            for w in N[i] & C:
                                mark = clip(degree(y, C, A)), clip(degree(w, B, A))
                                if b == c:
                                    mark = sorted(mark)
                                key = (*mark, len(A & N[y] & N[w]))
                                x, y0 = dot(f[y] + f[w], f[i])
                                for j, val in enumerate((x * x + y0 * y0, x * p[i], p[i] ** 2)):
                                    cov[o, key, j] += 50 * scale * val / (b * c)
        for key, value in trace.items():
            self.put(self.s.var("residual", *key), value)
        for key, value in swap.items():
            if ("swap", *key) in self.s.ids:
                self.put(self.s.var("swap", *key), value)
        for key, value in cov.items():
            self.put(self.s.var("path_cov", *key), value)
        remaining = set(scatter)
        for (o, side), table in self.scatter.items():
            for key, row in table.items():
                for hit, cell in row.items():
                    for name in ("E", "Z", "w", "norm", "r", "t", "mass"):
                        tag = o, side, key, hit, name
                        actual = getattr(cell, name)
                        if name == "Z" or name == "E" and cell.n != 1:
                            self.put(actual, scatter[tag])
                        self.check("scatter", actual, scatter[tag])
                        remaining.remove(tag)
        assert not remaining


def incidence(A, B, C, i, j, edge):
    u, v = P(B, f[i]), P(C, f[i])
    first = f[i] if edge else P(B, v)
    cols = [dot(f[j], w) for w in (first, P([31], f[i]), u - P(A, u), v - P(A, v), P(C, u))]
    return [[mul(y, w) / (p[i] * p[j]) for w in cols] for y in cols]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    control = Check()
    control.run()
    print(len(control.values), "assigned,", dict(control.tests))
