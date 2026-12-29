"""Rebuild the base rows using a separate coefficient algebra and combinatorics.

The sole inputs to the reconstruction are variable names with IDs and the
ordered list of oriented profile names (to align columns). No generator
helpers, row formulas, proof text or pre-computed controls are imported
by the reconstruction. audit_model is loaded by the comparison driver.
"""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product, permutations, combinations, combinations_with_replacement
from math import gcd, prod
from pathlib import Path
import sys


class L(dict):
    def __add__(a, b):
        z = L(a)
        for k, v in b.items():
            z[k] = z.get(k, 0) + v
            if not z[k]:
                del z[k]
        return z

    def __sub__(a, b):
        return a + (-1 * b)

    def __rmul__(a, c):
        return L((k, v * c) for k, v in a.items() if v * c)

    def __neg__(a):
        return -1 * a


O = L()


def total(it):
    c = Counter()
    for x in it:
        c.update(x)
    return L((k, v) for k, v in c.items() if v)


def mat(n, func):
    return [[func(i, j) for j in range(n)] for i in range(n)]


def ix(a, idx):
    return [[a[i][j] for j in idx] for i in idx]


def sparse(a):
    return tuple(sorted((i, x) for i, x in a.items() if x))


def primitive(a):
    terms = sparse(a)
    if not terms:
        return terms
    c = gcd(*(v for _, v in terms)) * (1 if terms[0][1] > 0 else -1)
    return tuple((i, v // c) for i, v in terms)


modules = set("model projections twice marginals d19 variance19 coupled fan".split())


class Comparison:
    def __init__(self, s):
        self.target = defaultdict(Counter)
        self.actual = defaultdict(Counter)
        self.blocks = defaultdict(list)
        self.stats = Counter()
        self.entries = Counter()
        # Identify excluded rows by complete coefficient maps, independent
        # of line numbering and of the two rows sharing a source line.
        one = L({0: 1})
        D, C, Qtot = [L({s.ids["four", "sum", c]: 32}) for c in "DCQ"]
        excluded = {
            sparse(row)
            for row in (
                4 * Qtot + 3 * one - 8 * (D + C),
                11 * one - 8 * D,
                294 * one + 5 * Qtot - 20 * (D + 2 * C),
            )
        }
        for kind in ("eq", "pos", "blocks"):
            for idx, (f, _) in enumerate(s.origins[kind]):
                mod = f.removesuffix(".py")
                if mod not in modules:
                    continue
                row = getattr(s, kind)[idx]
                if mod == "coupled" and kind == "pos" and sparse(row) in excluded:
                    excluded.remove(sparse(row))
                    continue
                self.stats[mod, kind] += 1
                if kind == "blocks":
                    self.blocks[mod].append((idx, row))
                elif kind == "eq" and mod in ("model", "projections"):
                    self.target["eq", "base"][primitive(row)] += 1
                else:
                    self.target[kind, mod][sparse(row)] += 1
        assert not excluded
        self.nblock = Counter()

    def eq(self, mod, *rows):
        if mod in ("model", "projections"):
            for row in rows:
                if row:
                    self.actual["eq", "base"][primitive(row)] = 1
        else:
            self.actual["eq", mod].update(map(sparse, rows))

    def pos(self, mod, *rows):
        self.actual["pos", mod].update(map(sparse, rows))

    def block(self, mod, m):
        idx, t = self.blocks[mod][self.nblock[mod]]
        self.nblock[mod] += 1
        n = len(m)
        assert n == len(t), (mod, idx, n, len(t))
        for i in range(n):
            assert len(m[i]) == len(t[i]) == n
            for j in range(n):
                b = m[i][j]
                if b != t[i][j]:
                    assert sparse(b) == sparse(t[i][j]), (
                        mod,
                        idx,
                        i,
                        j,
                        sparse(b)[:8],
                        sparse(t[i][j])[:8],
                    )
        self.entries[mod] += n * n

    def report(self):
        for key in sorted(set(self.target) | set(self.actual)):
            a, b = self.target[key], self.actual[key]
            if a != b:

                def diff(u, v):
                    w = u - v
                    return sum(w.values()), str(list(w.items())[:2])[:350]

                print("difference", key, "pinned-only", diff(a, b), "rebuilt-only", diff(b, a))
        assert self.actual == self.target
        assert self.nblock == Counter({m: len(l) for m, l in self.blocks.items()})
        print("module                 eq      pos    blocks   matrix entries")
        for m in sorted(modules):
            print(
                "%-19s %5d   %6d    %5d       %9d"
                % (m, *[self.stats[m, k] for k in ("eq", "pos", "blocks")], self.entries[m])
            )
        print(
            "total               %5d   %6d    %5d       %9d"
            % (
                *[sum(self.stats[m, k] for m in modules) for k in ("eq", "pos", "blocks")],
                sum(self.entries.values()),
            )
        )


# All triangle-free induced graphs. Treat the choice of a new edge as a bit,
# independent of the order in which the vertices were selected.
def graphs(col, forced=None):
    forced = forced or {}
    pairs = [e for e in combinations(range(len(col)), 2) if col[e[0]] != col[e[1]]]
    fixed = {e for e, v in forced.items() if v}
    if not fixed.issubset(pairs):
        return
    free = [e for e in pairs if e not in forced]
    for bits in product((False, True), repeat=len(free)):
        edges = fixed | {e for e, b in zip(free, bits) if b}
        if not any(set(combinations(T, 2)) <= edges for T in combinations(range(len(col)), 3)):
            yield tuple(sorted(edges))


@lru_cache(None)
def label(c, E, m):
    choices = []
    for new in permutations(range(len(c))):

        def relabel(t):
            return tuple(sorted(new[i] for i in t))

        raw = [c[new.index(i)] for i in range(len(c))]
        # First occurring color gets smallest label.
        cc = tuple(sorted(set(raw), key=raw.index).index(t) for t in raw)
        choices.append((cc, tuple(sorted(map(relabel, E))), relabel(m)))
    return min(choices)


class Rebuild:
    def __init__(self, ids, keys, test):
        self.ids = ids
        self.keys = keys
        self.eq = test.eq
        self.pos = test.pos
        self.block = test.block
        self.one = self.var("moment", (), (), ())
        assert self.one == {0: 1}

    def var(self, *k):
        return L({self.ids[k]: 1})

    def mass(self, r, t, mod="model"):
        self.pos(mod, t, 10 * r - 9 * t)

    def moment(self, c, E, m=()):
        if len(m) == 2 and m not in E:
            return O
        return self.var("moment", *label(c, E, m))

    def exchange(self):
        for n in range(5):
            for c in product(range(3), repeat=n):
                if c != label(c, (), ())[0]:
                    continue
                for E in graphs(c):
                    if (c, E) != label(c, E, ())[:2]:
                        continue
                    r = self.moment(c, E)
                    p = [self.moment(c, E, (i,)) for i in range(n)]
                    self.pos("model", r)
                    for x in p:
                        self.mass(r, x)
                    for i, j in E:
                        for sign in (-1, 1):
                            self.pos("model", p[i] + p[j] + sign * 2 * self.moment(c, E, (i, j)))
                    if n == 4:
                        continue
                    for a in range(3):
                        D = c + (a,)
                        paths = list(graphs(D, {z: z in E for z in combinations(range(n), 2)}))

                        def ave(m):
                            return total(self.moment(D, J, m) for J in paths)

                        for m in [()] + [(i,) for i in range(n)] + list(E):
                            self.eq("model", self.moment(c, E, m) - ave(m))
                        known = [i for i in range(n) if c[i] == a]
                        h = 10 - len(known)
                        self.eq("model", 10 * r - total(p[i] for i in known) - h * ave((n,)))
                        for i in range(n):
                            if i not in known:
                                self.eq(
                                    "model",
                                    p[i]
                                    - total(self.moment(c, E, tuple(sorted((i, j)))) for j in known)
                                    - h * ave((i, n)),
                                )

    def direct(self, c, E, pinned, mark, times):
        """Two anchors and up to two extra summation indices.

        'pinned' cells identify distinct summation indices in a Gram entry.
        'times' cells impose extra counts, allowing repetition. Enumerate
        collisions before extending the labelled graph. Each distinct
        assignment of indices has the falling factorial multiplicity.
        """
        atoms = pinned + times
        patterns = [atoms]
        if len(atoms) == 2 and len(pinned) < 2 and atoms[0] == atoms[1]:
            patterns.append(atoms[:1])
        out = O
        for distinct in patterns:
            col = c + tuple(a for a, u in distinct)
            mult = prod(10 - col[:i].count(col[i]) for i in range(2, len(col)))
            must = {(0, 1): bool(E)}
            for i, (_, mask) in enumerate(distinct, 2):
                must[0, i] = bool(mask & 1)
                must[1, i] = bool(mask & 2)
            out += mult * total(self.moment(col, J, mark) for J in graphs(col, must))
        return out

    def match(self, group):
        c, E, _ = group[0].key
        cells = sorted(set(cell for p in group for cell in p.cells))
        # Gram terms to match, labelled by their additional event cells.
        terms = [((), ()), ((), (0,)), ((), (1,))]
        if E:
            terms.append(((), (0, 1)))
        for v in cells:
            terms.append(((v,), (2,)))
            for i in range(2):
                if v[1] & (1 << i):
                    terms.append(((v,), (i, 2)))
        for u, v in combinations(cells, 2):
            if u[0] != v[0] and not (u[1] & v[1]):
                terms.append(((u, v), (2, 3)))
        for incl, m in terms:
            for n in range(3 - len(incl)):
                for tail in combinations_with_replacement(cells, n):

                    def term(p):
                        if not m:
                            return p.r
                        ids = [1, 2] + [p.cellidx[v] for v in incl]
                        return p.dot(ids[m[0]], ids[m[-1]])

                    right = total(
                        prod(p.n[a][u - 1] for a, u in tail) * term(p)
                        for p in group
                        if all(v in p.cellidx for v in incl)
                    )
                    self.eq("model", self.direct(c, E, incl, m, tail) - right)

    def profiles(self):
        # The first member of each orbit is named in the input dictionary.
        # Derive all orientations and all stabilizer equations from that.
        data = {}
        for name in self.ids:
            if len(name) != 2 or name[1] != "r" or not isinstance(name[0], tuple):
                continue
            key = name[0]
            p = Profile.base(self, key)
            for forward in (True, False):
                for switch in (False, True) if not p.dest else (False,):
                    u = Profile.rotate(p, forward, switch)
                    if u.key not in data:
                        data[u.key] = u
                    else:
                        w = data[u.key]
                        for i, j in combinations_with_replacement(range(len(w.g)), 2):
                            self.eq(
                                "projections",
                                w.g[i][j]
                                - u.dot(u.labels.index(w.labels[i]), u.labels.index(w.labels[j])),
                            )
        assert set(data) == set(self.keys)
        self.all = [data[k] for k in self.keys]
        self.groups = defaultdict(list)
        for p in self.all:
            self.groups[p.dest, p.d].append(p)
        self.degrees = sorted(set(p.d for p in self.all if not p.dest))
        self.undirected = [d for d in self.degrees if d <= d[::-1]]
        self.same = [p for p in self.all if not p.dest]
        self.cross = [p for p in self.all if p.dest]
        for group in [
            self.same,
            [p for p in self.cross if not p.edge],
            [p for p in self.cross if p.edge],
        ]:
            self.match(group)

    def orientations(self, s):
        # Check that every source orientation is the projection and cell
        # labelling used by the independent reconstruction, including
        # representatives not retained in the two certificates.
        for p in self.all:
            t = s.pairs[p.key]
            assert t.r == p.r and t.g == p.g and t.cells == p.cells and t.projections == p.pr
            assert p.d == t.degree() and p.e == t.degree(1)
            for a in [1, 2]:
                assert set(t.neighbours(a)) == set(p.N(a))
                assert set(t.proj(0, a)) == set(p.P(a))
                assert set(t.proj(1, a)) == set(p.P(a, 1))
            if p.edge:
                assert s.energy[p.n] == p.en

    def projected(self):
        self.byedge = {}
        for p in self.cross:
            if p.edge:
                self.block("projections", [[p.v, p.x], [p.x, p.en]])
                self.pos("projections", p.t - p.en)
                assert (p.d, p.e) not in self.byedge
                self.byedge[p.d, p.e] = p
        self.common = {}
        for d in self.degrees:
            A = self.groups[0, d]
            B = self.groups[1, d]
            leads = lambda p: [[0], [1], p.N(1), p.N(2), p.P(1), p.P(2)]
            root = mat(6, lambda i, j: total(p.dot(leads(p)[i], leads(p)[j]) for p in A))
            self.common[d] = root
            # A fixed root against the same-context or cross-context
            # partner sum. Gram columns are grouped after root summation.
            for dest, part in enumerate([A, B]):
                if dest:
                    for i, j in product((0, 1, 2, 3, 5), repeat=2):
                        self.eq(
                            "projections",
                            root[i][j] - total(p.dot(leads(p)[i], leads(p)[j]) for p in part),
                        )

                def column(p, i):
                    # P_B against f_j from B equals the original pairing.
                    return p.x if dest and i == 4 else p.dot(leads(p)[i], 2)

                for i in range(6):
                    self.eq(
                        "projections",
                        root[i][0]
                        - (9 + dest) * total(column(p, i) for p in part)
                        - (O if dest else root[i][1]),
                    )

                def record(p):
                    return (p.edge, tuple(x[2] for x in p.n), p.e)

                self.block(
                    "projections",
                    arrow(
                        ix(root, range(1, 6)),
                        part,
                        record,
                        lambda p: [column(p, i) for i in range(1, 6)],
                        9 + dest,
                    ),
                )
            for a in (1, 2):
                for op in ("N", "P"):
                    self.eq(
                        "projections",
                        total(
                            9 * p.dot(getattr(p, op)(a), p.P(3 - a, 1))
                            - p.dot(getattr(p, op)(a), 0)
                            for p in A
                        ),
                    )
            for dest, a in ((0, 1), (0, 2), (1, 2)):
                for both in (True, False):
                    self.middle(d, dest, a, both)
            self.fan(d)
            for dest in (0, 1):
                self.capacity(d, dest)
        # Reversing the same-context pair produces the same unordered
        # middle event. Check the full nine marks before deduplication.
        for p in self.same:
            if p.n[1][2]:
                rev = tuple((j, i, k) for i, j, k in p.n)
                q = self.bycounts[0, False, rev]
                if self.seq[p.key] >= self.seq[q.key]:
                    u = marks(p, 1, True)
                    v = marks(q, 1, True)
                    self.eq(
                        "projections",
                        *(u[i] - v[j] for i, j in enumerate((0, 8, 2, 5, 7, 3, 6, 4, 1))),
                    )

    def middle(self, d, dest, a, both):
        # Sum the (i,z) edge first and then mark a new j.  Nine choices
        # if j shares i's context, ten otherwise.
        forward = self.groups[dest, d]
        view = d if a == 1 else d[::-1]
        edges = [p for p in self.groups[1, view] if p.edge]

        def weight(p):
            k = p.e[dest]
            return k - (dest == 0) if both else 10 - k

        def costs(p):
            line = [weight(p) * x for x in (p.r, p.t, p.v, p.x, p.en)]
            if both:
                line += [p.v, p.x] if dest else [p.v - p.x, p.x - p.en]
            return line

        left = [costs(p) for p in edges]
        right = [marks(p, a, both) for p in forward if p.n[a][2 if both else 0]]
        for k in range(7 if both else 5):
            self.eq(
                "projections",
                10 * total(w[k] for w in left) - (9 + dest) * total(w[k] for w in right),
            )

    def capacity(self, d, dest):
        # Each marked triple has actual other degree q and upper
        # bound b given by the two endpoints. The residual selects q<=k<b.
        edges = []
        for p in self.groups[1, d]:
            if p.edge and p.e[dest] > (not dest):
                edges.append((p.e[1 - dest], p.e[dest] - (not dest), (p.r, p.t, p.v, p.x, p.en)))
        triples = []
        for p in self.groups[dest, d[::-1] if dest else d]:
            if p.n[1 + dest][2]:
                bound = 10 - (p.e[0] if dest else sum(p.n[2]))
                triples.append((bound, marks(p, 1 + dest, True)))
        for k in sorted(set(b for b, _ in triples if any(q > b for q, _, _ in edges))):

            def residue(i):
                return 10 * total(n * w[i] for q, n, w in edges if q <= k) - (9 + dest) * total(
                    w[i] for b, w in triples if b <= k
                )

            r, t, w, x, e = map(residue, range(5))
            self.pos("marginals", r, 10 * r - 9 * t, 10 * r - 9 * w, t - e)
            self.block("marginals", [[w, x], [x, e]])

    def fan(self, d):
        A, B, C = self.groups[0, d], self.groups[1, d], self.groups[1, d[::-1]]

        # Sum over the edge endpoint in each of two orders.
        def Z(p, h):
            return [p.N(1), p.N(2), p.P(2)][h]

        for h in (1, 2):
            self.eq(
                "fan",
                9 * total(p.dot(Z(p, h), p.N(1, 1)) for p in A)
                - 10 * total(p.e[0] * p.dot(Z(p, h), 2) for p in B),
            )
        for h in (0, 1, 2):
            self.eq(
                "fan",
                10 * total(p.dot(Z(p, h), p.N(0, 1)) for p in B)
                - total(9 * p.e[0] * p.dot(Z(p, h), 2) + d[0] * p.dot(Z(p, h), 1) for p in A),
            )
        self.eq(
            "fan",
            total(p.dot(p.N(1), p.N(2, 1)) for p in B)
            - total(p.e[1] * p.dot(p.N(2), 2) for p in C),
        )
        self.eq("fan", total(10 * p.dot(p.N(1), p.P(2, 1)) - p.dot(p.N(1), 0) for p in B))

    def second(self):
        for d in self.undirected:
            root = ix(self.common[d], range(1, 6))

            def other(index):
                return 1 + ((index - 1) ^ 1)

            def aux(i, j):
                key = tuple(sorted((i, j)))
                if d[0] == d[1]:
                    key = min(key, tuple(sorted(map(other, key))))
                return self.var("twice", d, key)

            def through(p):
                return p.dot(p.N(1), p.P(2, 1))

            def entry(i, j):
                if i > j:
                    return entry(j, i)
                if j < 5:
                    return root[i][j]
                if not i:
                    return O
                if i % 2 != j % 2:
                    return O if i < 5 else aux(i, j)
                k = 1 + (i - 1) % 4
                l = j - 4
                if k == l and l <= 2:
                    t = d if l == 1 else d[::-1]
                    return 10 * total(through(p) for p in self.groups[1, t] if p.edge)
                return aux(k, l)

            top = mat(9, entry)

            def columns(p):
                S = [p.N(1), p.N(2), p.P(1), p.P(2)]
                return (
                    [p.x]
                    + [p.dot(k, 2) for k in S]
                    + [p.dot(k, p.P(2 - i % 2, 1)) for i, k in enumerate(S)]
                )

            def group(p):
                return (tuple(min(2, x[2]) for x in p.n[1:]), p.e)

            self.block("twice", arrow(top, self.groups[0, d], group, columns, 9, include_root=True))
            for s in range(1 if d[0] == d[1] else 2):
                orient = d if s == 0 else d[::-1]
                indices = [0] + [k if not s else other(k) for k in (1, 2, 3, 4, 5, 6, 8)]

                def col(p):
                    u = p.dot(2, p.N(2))
                    y = p.dot(2, p.P(2))
                    return [p.x, p.dot(2, p.N(1)), u, p.x, y, through(p), u, y]

                self.block(
                    "twice",
                    arrow(
                        ix(top, indices),
                        self.groups[1, orient],
                        lambda p: (p.edge, p.n[2][2]),
                        col,
                        10,
                    ),
                )

    def frame(self):
        # q,w,m,y aggregate one neighboring sector. H is the second
        # moment of t. The normalization of products in IDs is one half.
        self.r = {}
        self.t = {}
        self.h = {}
        for d in self.degrees:
            P = self.groups[0, d]
            self.r[d] = total(p.r for p in P)
            self.t[d] = total(p.t for p in P)
            self.h[d] = 2 * self.var("d19", "half_second", min(d, d[::-1]))
        wedges = defaultdict(list)
        self.wedges = {}
        for (d, e), p in self.byedge.items():
            name = tuple(sorted((d, e)))
            z = self.var("d19", "square", name)
            y = 2 * self.var("d19", "half_product", name)
            a, b = cap(d)
            self.pos("d19", a * z - b * p.en, a * p.v - b * y)
            if d[0] == 2 and d[1] in (2, 3, 4, 5):
                slope = corner(d)[1]
                k, l = slope.as_integer_ratio()
                reverse = self.byedge[e, d].en
                self.pos("d19", 9 * l * (a * z - b * p.en) - b * k * (10 * z - 9 * reverse))
            if d <= e:
                c, f = cap(e)
                self.pos("d19", a * c * p.r - b * c * p.t - a * f * p.v + b * f * y)
                self.block("d19", [[z, p.x], [p.x, y]])
            defect = 100 * p.r - 90 * (p.t + p.v) + 81 * y
            wedges[d].append((z, p.en, p.v, y, defect))
        for d in self.degrees:
            self.wedges[d] = tuple(10 * total(col) for col in zip(*wedges[d]))
        for d in self.degrees:
            r, t, h = self.r[d], self.t[d], self.h[d]
            self.pos("d19", 100 * r - 90 * t - self.wedges[d][4])
            if d > d[::-1]:
                continue
            a, b = cap(d)
            # q = norm^2, w = t norm^2, m = sector mass times 10,
            # y = t m. Last coordinate (defects) is not used here.
            B, C = [self.wedges[u][:4] for u in (d, d[::-1])]
            R = tuple(u - v - w for u, v, w in zip((r, t, 10 * r, 10 * t), B, C))
            self.pos("d19", a * R[0] - b * R[1])
            self.block("d19", [[R[0], t], [t, R[3]]])
            self.pos("variance19", a * t - b * h)
            classes = [(d[0], B)]
            if d[0] != d[1]:
                classes.append((d[1], C))
            classes.append((11 - sum(d), R))
            for k, (q, w, m, y) in classes:
                A = 10 * k * w - 9 * h
                J = 10 * k * t - 9 * y
                self.pos("variance19", a * (10 * k * q - 9 * t) - b * A)
                self.block(
                    "variance19",
                    [
                        [A, J, O, O],
                        [J, 10 * k * m, 9 * y, 9 * m],
                        [O, 9 * y, 9 * h, 9 * t],
                        [O, 9 * m, 9 * t, 9 * r],
                    ],
                )
            vectors = (B, C, R)

            def gram(i, j):
                if not i and not j:
                    return h
                if i * j == 0:
                    return vectors[i + j - 1][1]
                return O if i != j else vectors[i - 1][0]

            self.block("variance19", mat(4, gram))
        self.pos("d19", 20 * self.one - 3 * total(row[4] for row in self.wedges.values()))

    def coupled(self):
        diagonal = {d: self.var("four", "diag", d) for d in self.degrees}
        mixed = {d: self.var("four", "diag_mix", min(d, d[::-1])) for d in self.degrees}
        q = {d: row[0] for d, row in self.wedges.items()}
        w = {d: row[1] for d, row in self.wedges.items()}
        for d in self.undirected:
            e = d[::-1]
            r, t, h = self.r[d], self.t[d], self.h[d]
            m = mixed[d]
            self.block(
                "coupled",
                [
                    [r, t, q[d], q[e]],
                    [t, h, w[d], w[e]],
                    [q[d], w[d], diagonal[d], m],
                    [q[e], w[e], m, diagonal[e]],
                ],
            )
            self.pos("coupled", m, q[d] - diagonal[d] - m, q[e] - diagonal[e] - m)
        sums = defaultdict(list)
        K = diagonal.copy()
        U = mixed.copy()
        V = defaultdict(L)
        seen = {}
        for p in self.same + self.cross:
            if p.edge:
                continue
            d, e = p.d, p.e
            n = tuple(row[2] for row in p.n[1 + p.dest :])
            normal = (tuple(sorted((d, e))), n)
            mirror = (tuple(sorted((d[::-1], e[::-1]))), n[::-1]) if not p.dest else normal
            key = (p.dest, min(normal, mirror))
            val = 2 * self.var("four", "product", key)
            sums[p.dest, d].append(val)
            entries = []
            for side, b in enumerate(n):
                canonical = 0 if normal == mirror else side ^ int(mirror < normal)
                entries.append(self.var("four", "norm", key, canonical) if b else O)
            mix = self.var("four", "mix", key) if len(n) == 2 and all(n) else O
            if p.dest:
                V[d[::-1]] += 10 * entries[0]
            else:
                K[d] += 9 * entries[0]
                U[d] += 9 * mix
            if key in seen:
                assert seen[key] == p.r
                continue
            seen[key] = p.r
            a, b = cap(d)
            c, h = cap(e)
            self.pos(
                "coupled",
                a * c * p.r - b * c * p.t - a * h * p.v + b * h * val,
                a * p.v - b * val,
                c * p.t - h * val,
            )
            # Keep all nonzero directions, including duplicate *diagonal*
            # entries for symmetric pairs.
            if not any(n):
                self.pos("coupled", val)
                continue
            idx = [k for k, u in enumerate(n) if u]

            def component(i, j):
                if i > j:
                    return component(j, i)
                if i == 0:
                    if j == 0:
                        return val
                    return p.dot(2, p.P(1 + p.dest + idx[j - 1]))
                if i == j:
                    return entries[idx[i - 1]]
                return mix

            self.block("coupled", mat(1 + len(idx), component))
            for i in idx:
                if i == 1 and normal == mirror:
                    continue
                self.pos("coupled", p.r - 4 * entries[i])
        for d in self.degrees:
            self.eq(
                "coupled",
                10 * self.t[d] - self.h[d] - 9 * total(sums[0, d]),
                10 * self.t[d] - self.wedges[d][3] - 10 * total(sums[1, d]),
            )
        D, C, Qtot = [32 * self.var("four", "sum", c) for c in "DCQ"]
        self.eq(
            "coupled",
            Qtot - 60 * total(q.values()),
            8 * D - 480 * total(K.values()) + 4 * Qtot - 3 * self.one,
            C - 60 * total(U.values()),
            C - 60 * total(V.values()),
        )
        self.pos("coupled", 81 * self.one - 4 * Qtot)
        for d in self.degrees:
            self.eq("coupled", V[d] - self.var("four", "C", d))
            if d > d[::-1]:
                continue
            e = d[::-1]
            if e != d:
                self.eq("coupled", U[d] - U[e])
            self.block("coupled", [[q[d] - K[d], -U[d]], [-U[d], q[e] - K[e]]])
            r, t = self.r[d], self.t[d]
            # Compressions of P_A,P_B,P_C to g_i,P_B g_i,P_C g_i.
            G = [[r, q[d], q[e]], [q[d], q[d], O], [q[e], O, q[e]]]
            HA = [[r, q[d], q[e]], [q[d], K[d], U[d]], [q[e], U[d], K[e]]]
            HB = [[q[d], q[d], O], [q[d], q[d], O], [O, O, V[e]]]
            HC = [[q[e], O, q[e]], [O, V[d], O], [q[e], O, q[e]]]
            self.block(
                "coupled",
                mat(
                    3, lambda i, j: 420 * G[i][j] - 200 * (HA[i][j] + HB[i][j] + HC[i][j]) + 18 * t
                ),
            )


@lru_cache(None)
def corner(d):
    # Maximize the concave inverse sum of reciprocals. Enumerate
    # interior, individual faces and corners; verify the supporting plane.
    X, Y = [(Q(a - 1, 9), Q(a, 9)) for a in d]
    points = [(Q(1, 3), Q(1, 3)), *product(X, Y)]
    points.extend((x, (1 - x) / 2) for x in X)
    points.extend(((1 - y) / 2, y) for y in Y)
    for x, y in points:
        z = 1 - x - y
        if min(x, y, z) <= 0 or not (X[0] <= x <= X[1] and Y[0] <= y <= Y[1]):
            continue
        p = 1 / (1 / x + 1 / y + 1 / z)
        a, b = [p * p * (1 / u**2 - 1 / z**2) for u in (x, y)]
        if all(a * (u - x) + b * (v - y) <= 0 for u, v in product(X, Y)):
            return p, a, b
    raise AssertionError(d)


def cap(d):
    p = corner(d)[0]
    if 1 in d:
        p = min(p, Q(1, 25))
    return (10 * p).as_integer_ratio()


def marks(p, a, both):
    mask = 3 if both else 1
    n = p.n[a][mask - 1]
    z = p.cellidx[a, mask]
    u = p.pr[0, a, mask]
    l = [n * p.r, n * p.t, p.dot(z, z), p.dot(1, z), p.dot(u, u)]
    if both:
        v = p.pr[1, a, mask]
        l.extend([p.dot(2, z), p.dot(u, v), p.dot(v, v), n * p.v])
    return l


def arrow(top, pairs, group, entry, factor, include_root=False):
    data = defaultdict(list)
    for p in pairs:
        data[group(p)].append(entry(p) + [p.v])
    cols = [[factor * total(line) for line in zip(*grp)] for grp in data.values()]
    if include_root:
        cols.append(top[0] + [top[0][0]])
    n = len(top)

    def value(i, j):
        if i < n:
            return top[i][j] if j < n else cols[j - n][i]
        if j < n:
            return cols[i - n][j]
        return cols[i - n][-1] if i == j else O

    return mat(n + len(cols), value)


class Profile:
    def __init__(self, test, key):
        self.key = key
        self.c, edges, self.n = key
        self.dest = self.c[1]
        self.edge = bool(edges)
        self.test = test
        self.en = test.var("energy", self.n) if self.edge else O

        def deg(i):
            return tuple(
                self.n[a][i] + self.n[a][2] + int(self.edge and self.c[1 - i] == a)
                for a in range(3)
                if self.c[i] != a
            )

        self.d, self.e = map(deg, (0, 1))

    @classmethod
    def base(cls, test, key):
        p = cls(test, key)

        def var(*tail):
            return test.var(key, *tail)

        p.r = var("r")
        p.cells = [(a, b) for a in range(3) for b in (1, 2, 3) if p.n[a][b - 1]]
        p.cellidx = {v: i for i, v in enumerate(p.cells, 3)}
        p.pr = {}
        for a, b in p.cells:
            if a not in p.c:
                for i in [0, 1]:
                    if b & (1 << i):
                        p.pr[i, a, b] = 3 + len(p.cells) + len(p.pr)
        p.labels = ["psi", 0, 1] + p.cells + list(p.pr)

        def state(j):
            if j == 0:
                return 10 * p.r
            if j <= 2:
                return var(j - 1)
            if j < 3 + len(p.cells):
                return var(j, j)
            i, a, b = p.labels[j]
            return gram(p.cellidx[a, b], i + 1)

        def gram(i, j):
            # Reduce via self-adjointness, direct orthogonality and
            # orthogonality of masks with a shared neighboring root.
            if i < j:
                return gram(j, i)
            if not j:
                return state(i)
            if i <= 2:
                return state(i) if i == j else var("x") if p.edge else O
            L = p.labels[i]
            a, b = L[-2:]
            if j <= 2:
                if not b & (1 << (j - 1)):
                    return O
                if len(L) == 2:
                    return var(i, j)
                return var("norm", L[0], p.cellidx[a, b]) if j == L[0] + 1 else var("cross", a)
            R = p.labels[j]
            c, e = R[-2:]
            if a == c and b == e:
                if len(L) == 2:
                    return state(i)
                if len(R) == 2:
                    return state(i)
                return gram(i, R[0] + 1)
            if a == c or b & e:
                return O
            return var(i, j) if len(L) == 2 else var("entry", i, j)

        p.g = mat(len(p.labels), gram)
        p.t, p.v, p.x = p.g[1][1], p.g[2][2], p.g[1][2]
        test.block("model", p.g)
        test.pos("model", p.r)
        for t in (p.t, p.v):
            test.mass(p.r, t)
        for (a, b), i in p.cellidx.items():
            test.mass(p.n[a][b - 1] * p.r, p.g[i][i])
        for a in range(3):
            loc = [i + 1 for i in range(2) if p.c[i] == a] + [
                v for (c, b), v in p.cellidx.items() if c == a
            ]
            size = 10 - p.c.count(a) - sum(p.n[a])
            test.mass(size * p.r, 10 * p.r - p.dot(loc, 0))
            for i in range(2):
                if p.c[i] != a:
                    test.eq("model", state(i + 1) - p.dot(loc, i + 1))
        if not p.dest and all(row[2] == 0 for row in p.n):
            test.pos("projections", 10 * p.r - 9 * p.t - p.v, 10 * p.r - 9 * p.v - p.t)
        return p

    @classmethod
    def rotate(cls, p, forward, switch):
        # Context relabeling and root exchange act on the masks.
        order = (0, 2, 1) if switch else (1, 0, 2) if p.dest and not forward else (0, 1, 2)

        def root(i):
            return i if forward else 1 - i

        def mask(b):
            return b if forward else {1: 2, 2: 1, 3: 3}[b]

        n = tuple(tuple(p.n[a][mask(b) - 1] for b in (1, 2, 3)) for a in order)
        q = cls(p.test, (p.c, p.key[1], n))
        q.cells = [(order.index(a), mask(b)) for a, b in p.cells]
        q.pr = {(root(i), order.index(a), mask(b)): j for (i, a, b), j in p.pr.items()}
        q.cellidx = {v: i for i, v in enumerate(q.cells, 3)}
        q.labels = ["psi", 0, 1] + q.cells + list(q.pr)
        q.r = p.r
        q.g = p.g if forward else ix(p.g, [0, 2, 1, *range(3, len(p.g))])
        q.t, q.v, q.x = q.g[1][1], q.g[2][2], q.g[1][2]
        return q

    def N(self, a, i=0):
        cells = [j for (u, m), j in self.cellidx.items() if u == a and m & (1 << i)]
        if self.edge and a == self.c[1 - i]:
            cells.append(2 - i)
        return cells

    def P(self, a, i=0):
        return [v for (root, c, m), v in self.pr.items() if root == i and c == a]

    def dot(self, i, j):
        if isinstance(i, int):
            if isinstance(j, int):
                return self.g[i][j]
            i = [i]
        if isinstance(j, int):
            j = [j]
        return total(self.g[u][v] for u in i for v in j)


def run(s):
    check = Comparison(s)
    r = Rebuild(s.ids, tuple(s.pairs), check)
    r.exchange()
    print("Exchange generated", flush=True)
    r.profiles()
    r.orientations(s)
    r.seq = {p.key: i for i, p in enumerate(r.all)}
    r.bycounts = {(p.dest, p.edge, p.n): p for p in r.all}
    print("Profile orientations checked", len(r.all), flush=True)
    r.projected()
    print("Projections, capacities and fan generated", flush=True)
    r.second()
    print("Second projections generated", flush=True)
    r.frame()
    r.coupled()
    print("Frame and coupled sector constraints generated", flush=True)
    check.report()
    return r


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from audit_model import build

    run(build("leaf"))
