"""Small moments of labelled vertices and the two-root Gram constraints.

All coefficients are integers. The zeroth variable is identically 1.
Marks are empty for probability, (i,) for 10 p_i, (i,j) for 10 Re <f_i,f_j>.
Vertex indices start at zero. Colours 0,1,2 name the three contexts.
"""
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import prod


class Form(dict):
    def add(self, other, factor=1):
        for i, x in other.items():
            self[i] = self.get(i, 0) + factor * x
        return self

    def __add__(self, other):
        return Form(self).add(other)

    def __sub__(self, other):
        return Form(self).add(other, -1)

    def __rmul__(self, x):
        return Form().add(self, x)


def total(forms):
    result = Form()
    for form in forms:
        result.add(form)
    return result


def edge(i, j):
    return min(i, j), max(i, j)


@lru_cache(None)
def key(colours, edges, mark=(), rename=True):
    """Relabel vertices, optionally renaming contexts. The minimum names the orbit."""
    def names():
        for order in permutations(range(len(colours))):
            inv = {i: k for k, i in enumerate(order)}
            c = tuple(colours[i] for i in order)
            yield (tuple(tuple(dict.fromkeys(c)).index(a) for a in c) if rename else c,
                   tuple(sorted(edge(inv[i], inv[j]) for i, j in edges)),
                   tuple(sorted(inv[i] for i in mark)))
    return min(names())


@lru_cache(None)
def extensions(c, edges, a):
    """All allowed adjacency sets of a new vertex of colour a."""
    indices = [i for i, b in enumerate(c) if b != a]
    n = len(c)
    result = []
    for k in range(len(indices) + 1):
        for nb in combinations(indices, k):
            if any(e in edges for e in combinations(nb, 2)):
                continue
            result.append((nb, c + (a,), edges + tuple((i, n) for i in nb)))
    return result


class System:
    # The unequal-size control uses the same identities with named contexts.
    # This changes sampling counts, never the normalization X = 10 Re G.
    context_sizes = (10, 10, 10)
    rename_contexts = True

    def __init__(self):
        self.ids = {}
        self.eq, self.pos, self.blocks = [], [], []
        self.one = self.moment((), ())

    def var(self, *name):
        return Form({self.ids.setdefault(name, len(self.ids)): 1})

    def moment(self, c, edges, mark=()):
        return self.var('moment', *key(c, edges, mark, self.rename_contexts))

    def exchange(self):
        """One-vertex extensions through order four, including the state equations."""
        level = {((), ())}
        for n in range(5):
            nxt = set()
            for c, edges in sorted(level):
                r = self.moment(c, edges)
                p = [self.moment(c, edges, (i,)) for i in range(n)]
                self.pos.append(r)
                for q in p:
                    self.mass(q, r)
                for i, j in edges:
                    x = self.moment(c, edges, (i, j))
                    self.pos.extend([p[i] + p[j] - 2*x, p[i] + p[j] + 2*x])
                if n == 4:
                    continue
                for a in range(3):
                    ext = extensions(c, edges, a)
                    for _, d, e in ext:
                        nxt.add(key(d, e, (), self.rename_contexts)[:2])
                    def extra(mark):
                        return total(self.moment(d, e, mark) for _, d, e in ext
                                     if len(mark) != 2 or mark in e)
                    for m in [()] + [(i,) for i in range(n)] + list(edges):
                        self.eq.append(self.moment(c, edges, m) - extra(m))
                    t = self.context_sizes[a] - c.count(a)
                    self.eq.append(10*r - total(p[i] for i in range(n) if c[i] == a)
                                   - t*extra((n,)))
                    for i in range(n):
                        if c[i] == a:
                            continue
                        old = total(self.moment(c, edges, edge(i, j))
                                    for j in range(n) if c[j] == a and edge(i, j) in edges)
                        self.eq.append(p[i] - old - t*extra((i, n)))
            level = nxt

    def mass(self, x, r):
        # 1/132 <= p <= 1/9, x is scaled by 10
        self.pos.extend([66*x - 5*r, 10*r - 9*x])

    def profile(self, c, edges, counts):
        """Conditional Gram of the state, the two roots and sums over cells."""
        name = (c, edges, counts)
        r = self.var(name, 'r')
        p, q = (self.var(name, i) for i in (0, 1))
        x = self.var(name, 'x') if edges else Form()
        g = [[10*r, p, q], [p, p, x], [q, x, q]]
        self.pos.append(r)
        self.mass(p, r)
        self.mass(q, r)
        labels = []
        for a in range(3):
            for mask in (1, 2, 3):
                size = counts[a][mask-1]
                if not size:
                    continue
                j = len(g)
                w = self.var(name, j, j)
                self.mass(w, size*r)
                row = [w]
                for i in (0, 1):
                    row.append(self.var(name, j, i+1) if mask & (1 << i) else Form())
                for h, (b, t) in enumerate(labels):
                    row.append(self.var(name, j, h+3) if a != b and not mask & t else Form())
                for i, z in enumerate(row):
                    g[i].append(z)
                g.append(row + [w])
                labels.append((a, mask))
        for a in range(3):
            cols = [i+1 for i in (0, 1) if c[i] == a]
            cols += [j+3 for j, (b, _) in enumerate(labels) if b == a]
            rest = 10*r - total(g[0][j] for j in cols)
            left = self.context_sizes[a] - c.count(a) - sum(counts[a])
            self.mass(rest, left*r)
            for i in (0, 1):
                if c[i] != a:
                    self.eq.append(g[0][i+1] - total(g[i+1][j] for j in cols))
        self.blocks.append(g)
        return r, g, labels

    def product_moment(self, c, edges, mark, factors):
        """Multiply by cell sizes. Repeated selections of the same vertex are allowed."""
        if not factors:
            return self.moment(c, edges, mark)
        (a, mask), *tail = factors
        seen = sum(c[j] == a and sum(1 << i for i in (0, 1) if (i, j) in edges) == mask
                   for j in range(2, len(c)))
        result = seen*self.product_moment(c, edges, mark, tail) if seen else Form()
        for nb, d, e in extensions(c, edges, a):
            if sum(1 << i for i in nb if i < 2) == mask:
                result.add(self.product_moment(d, e, mark, tail), self.context_sizes[a]-c.count(a))
        return result

    def match(self, c, edges, table):
        """Match every entry to its expansion as a sum over labelled vertices."""
        cells = sorted(set(t for _, _, labels in table.values() for t in labels))

        def link(d, e, m, factor, *indices):
            # One extra count for cell entries and two for root entries, up to 4 vertices.
            for k in range(1 + min(4-len(d), 2 if len(d) == 2 else 1)):
                for terms in combinations_with_replacement(cells, k):
                    eq = factor*self.product_moment(d, e, m, terms)
                    for counts, (r, g, labels) in table.items():
                        w = prod(counts[a][mask-1] for a, mask in terms)
                        if not w or any(t not in labels for t in indices if isinstance(t, tuple)):
                            continue
                        idx = [t if isinstance(t, int) else 3+labels.index(t) for t in indices]
                        eq.add(g[idx[0]][idx[1]] if idx else r, -w)
                    self.eq.append(eq)

        link(c, edges, (), 1)
        for i in (0, 1):
            link(c, edges, (i,), 1, i+1, i+1)
        if edges:
            link(c, edges, (0, 1), 1, 1, 2)
        for a, mask in cells:
            d = c + (a,)
            e = edges + tuple((i, 2) for i in (0, 1) if mask & (1 << i))
            t = self.context_sizes[a] - c.count(a)
            link(d, e, (2,), t, (a, mask), (a, mask))
            for i in (0, 1):
                if (i, 2) in e:
                    link(d, e, (i, 2), t, i+1, (a, mask))
            for b, other in cells:
                if b <= a or other & mask:
                    continue
                ee = e + tuple((i, 3) for i in (0, 1) if other & (1 << i)) + ((2, 3),)
                link(d+(b,), ee, (2, 3), t*(self.context_sizes[b]-c.count(b)), (a, mask), (b, other))

    def bessel(self, table, degrees):
        """Group the other events of the first context by their profile."""
        partners = self.context_sizes[0]-1
        for u, v in degrees:
            top = [[Form() for _ in range(4)] for _ in range(4)]
            cols, diag = [], []
            for counts, (_, g, labels) in table.items():
                if tuple(m[0]+m[2] for m in counts[1:]) != (u, v):
                    continue
                groups = [[0], [1]] + [[3+j for j, (b, mask) in enumerate(labels)
                                         if b == a and mask & 1] for a in (1, 2)]
                for i, row in enumerate(groups):
                    for j, col in enumerate(groups):
                        top[i][j].add(total(g[s][t] for s in row for t in col))
                cols.append([partners*total(g[s][2] for s in row) for row in groups])
                diag.append(partners*g[2][2])
            # Include the singleton first root alongside the grouped columns.
            cols.append(top[1])
            diag.append(top[1][1])
            block = [row + [col[i] for col in cols] for i, row in enumerate(top)]
            for j, col in enumerate(cols):
                block.append(col + [q if j == i else Form() for i, q in enumerate(diag)])
            self.blocks.append(block)

    def build(self, degrees, min_edges=0):
        """The symmetric (10,10,10) problem. See audit_h33.py for named contexts."""
        self.exchange()
        if min_edges:
            self.pos.append(300*self.moment((0, 1), ((0, 1),)) - min_edges*self.one)
        for c, edges in [((0, 0), ()), ((0, 1), ()), ((0, 1), ((0, 1),))]:
            table = {}
            for pair in product(degrees, repeat=2):
                sides = [dict(zip([a for a in range(3) if a != c[i]], pair[i])) for i in (0, 1)]
                options = []
                for a in range(3):
                    l, r = [sides[i].get(a, 0) - len(edges)*int(c[1-i] == a) for i in (0, 1)]
                    options.append([(l-m, r-m, m) for m in range(1 if edges else min(l, r)+1)
                                    if l+r-m <= self.context_sizes[a]-c.count(a)])
                for counts in product(*options):
                    table[counts] = self.profile(c, edges, counts)
            self.match(c, edges, table)
            if c == (0, 0):
                self.bessel(table, degrees)
        self.eq = [row for row in self.eq if any(row.values())]
