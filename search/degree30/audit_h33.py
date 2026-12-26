"""Exact positive controls for the degree moments and projected-pair identities.

audit(sizes, G) takes an integer multiple G of a real state-weighted Gram
matrix, with events contiguous by context. Six named orderings share the same
exchange table. No averaging of contexts of different sizes is allowed.
Run with Python 3.10+ and assertions enabled. No optimizer or NumPy required.
"""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from math import comb, lcm, perm, prod

from model import System
from projections import Projected


def h33():
    """72 times the state-weighted Gram for AG(2,3) in the order of H33/h33.py."""
    points = list(product(range(3), repeat=2))
    lines = []
    for dx, dy in [(1, 0), (0, 1), (1, 1), (1, 2)]:
        for x, y in points:
            line = {(3*((x+t*dx) % 3) + (y+t*dy) % 3) for t in range(3)}
            if line not in lines:
                lines.append(line)
    assert len(lines) == 12
    G = [[0]*33 for _ in range(33)]
    for i in range(33):
        G[i][i] = 8 if i < 9 else 6
    for j, line in enumerate(lines):
        for i in line:
            for k in (9+j, 21+j):
                G[i][k] = G[k][i] = 2
        for k, other in enumerate(lines):
            if line.isdisjoint(other):
                G[9+j][21+k] = G[21+k][9+j] = 3
    return (9, 12, 12), G


def refined_h33():
    """Split one point and enough lines for all side degrees to be at least three."""
    _, G = h33()
    # Coefficients in sixteenths. Split two lines per direction in B,
    # and those two plus one extra line from the first direction in C.
    events = []
    for i in range(33):
        if i == 0:
            parts = (1, 15)
        elif i >= 9 and (i % 3 != 2 or i == 23):
            parts = (8, 8)
        else:
            parts = (16,)
        events.extend((i, t) for t in parts)
    H = [[G[i][j]*a*b if i != j else 16*G[i][i]*a*int(k == l)
          for l, (j, b) in enumerate(events)] for k, (i, a) in enumerate(events)]
    return (10, 20, 21), H


def psd_rank(matrix):
    """Integer symmetric elimination, skipping only identically zero rows."""
    n = len(matrix)
    assert all(len(row) == n for row in matrix)
    assert all(matrix[i][j] == matrix[j][i] for i, j in combinations(range(n), 2))
    a = [list(row) for row in matrix]
    last, rank = 1, 0
    for k in range(n):
        pivot = a[k][k]
        assert pivot >= 0, (k, pivot)
        if not pivot:
            assert not any(a[k][k:])
            continue
        for i in range(k+1, n):
            for j in range(i, n):
                v = pivot*a[i][j] - a[k][i]*a[k][j]
                assert v % last == 0
                a[i][j] = v // last
        last, rank = pivot, rank+1
    return rank


class Data:
    def __init__(self, sizes, G):
        n = sum(sizes)
        assert len(sizes) == 3 and min(sizes) >= 9 and len(G) == n
        assert all(isinstance(z, int) for row in G for z in row)
        self.rank = psd_rank(G)
        self.sizes = tuple(sizes)
        self.C = tuple(tuple(range(sum(sizes[:k]), sum(sizes[:k+1]))) for k in range(3))
        m = [G[i][i] for i in range(n)]
        D = sum(m[i] for i in self.C[0])
        assert all(0 < 9*t <= D for t in m)
        E = [set(j for j, z in enumerate(row) if i != j and z) for i, row in enumerate(G)]
        for group in self.C:
            assert all(not E[i].intersection(group) for i in group)
            assert all(sum(G[i][j] for j in group) == m[i] for i in range(n))
        assert all(not E[i] & E[j] for i in range(n) for j in E[i])
        self.E = E
        self.degrees = [tuple(len(E[i].intersection(g)) for g in self.C if i not in g)
                        for i in range(n)]
        # The last index represents the state. Vector coefficients have
        # denominator L so orthogonal projections use integer arithmetic.
        self.G = [list(row)+[t] for row, t in zip(G, m)] + [m+[D]]
        self.state = n
        self.L = lcm(*m)
        self.unit = D*self.L**2
        self.one = self.unit*lcm(*(self.sample(c) for c in product(range(3), repeat=4)))

    def sample(self, colours):
        return prod(perm(n, colours.count(a)) for a, n in enumerate(self.sizes))

    def vec(self, indices, root=None):
        """Coefficients of a sum or of a root projected to the given cell."""
        if root is None:
            return [(i, self.L) for i in indices]
        return [(i, self.G[i][root]*(self.L//self.G[i][i])) for i in indices]

    def x(self, u, v):
        """10 times the inner product in units of 1/self.unit."""
        return 10*sum(a*b*self.G[i][j] for i, a in u for j, b in v)


class Named(System):
    """Shared four-vertex table indexed by physical colours."""
    rename_contexts = False

    def __init__(self, data):
        self.data = data
        self.context_sizes = data.sizes
        self.values = {}
        super().__init__()

    def mass(self, x, r):
        # The 1/132 floor used by the ten-ten-ten model has stronger hypotheses.
        self.pos.extend([x, 10*r-9*x])

    def assign(self, form, value):
        if not form:
            assert value == 0
            return
        (j, c), = form.items()
        assert c and value % c == 0
        previous = self.values.setdefault(j, value//c)
        assert previous == value//c, (j, value)

    def evaluate(self, row):
        return sum(self.values[i]*c for i, c in row.items())

    def draw(self):
        """Direct labelled moments, independently of the exchange recursion."""
        t = self.data
        queries = defaultdict(dict)
        for key, idx in self.ids.items():
            if key[0] == 'moment':
                _, c, edges, mark = key
                queries[c].setdefault(edges, {})[mark] = idx
        for c, table in queries.items():
            sample = t.sample(c)
            assert t.one % (sample*t.unit) == 0
            factor = t.one//(sample*t.unit)
            pairs = list(combinations(range(len(c)), 2))
            sums = Counter()
            for u in product(*(t.C[a] for a in c)):
                if len(set(u)) != len(u):
                    continue
                edges = tuple((i, j) for i, j in pairs if u[j] in t.E[u[i]])
                for m, idx in table.get(edges, {}).items():
                    sums[idx] += t.unit if not m else 10*t.L**2*t.G[u[m[0]]][u[m[-1]]]
            for queries_on_edges in table.values():
                for j in queries_on_edges.values():
                    self.values[j] = factor*sums[j]


class View(Projected):
    """One ordering of the contexts, restricted to profiles of the given witness."""
    mass = Named.mass

    def __init__(self, bank, order):
        self.bank = bank
        self.order = order
        self.context_sizes = tuple(bank.context_sizes[a] for a in order)
        self.C = tuple(bank.data.C[a] for a in order)
        # Each split is a list of the nine marks of note 25 indexed by
        # (pair label, degree of the middle event, mark number).
        self.splits = {}
        self.truth = Counter()
        self.partners = {}
        super().__init__()

    def var(self, *name):
        return self.bank.var(self.order, *name)

    def moment(self, colours, edges, mark=()):
        return self.bank.moment(tuple(self.order[a] for a in colours), edges, mark)

    def observe(self):
        """Fill the actual two-root blocks using labelled cells, before any relabelling."""
        t = self.bank.data
        freq, grams, energy = Counter(), Counter(), Counter()
        for dest in (0, 1):
            c = (0, dest)
            factor = t.one//(t.unit*t.sample((self.order[0], self.order[dest])))
            for i, j in product(self.C[0], self.C[dest]):
                if i == j:
                    continue
                cells = {(a, mask): tuple(z for z in group if z not in (i, j)
                                          and (z in t.E[i])+2*(z in t.E[j]) == mask)
                         for a, group in enumerate(self.C) for mask in (1, 2, 3)}
                n = tuple(tuple(len(cells[a, m]) for m in (1, 2, 3)) for a in range(3))
                edges = ((0, 1),) if j in t.E[i] else ()
                key = c, edges, n
                if key not in self.pairs:
                    self.pairs[key] = self.pair_block(c, edges, n)
                p = self.pairs[key]
                self.partners[i, j] = key
                freq[key] += factor*t.unit
                V = [t.vec([z]) for z in (t.state, i, j)] + [t.vec(cells[x]) for x in p.cells]
                V += [None] * len(p.projections)
                for (u, a, mask), v in p.projections.items():
                    V[v] = t.vec(cells[a, mask], (i, j)[u])
                for a, v in enumerate(V):
                    for b, w in enumerate(V):
                        grams[key, a, b] += factor*t.x(v, w)
                if edges:
                    v = t.vec([j], i)
                    energy[n] += factor*t.x(v, v)
                for z in cells[1+dest, 3]:
                    k = len(t.E[z].intersection(self.C[dest]))
                    W, U, Z = t.vec([z], i), t.vec([z], j), t.vec([z])
                    sig = (t.unit, t.x(V[1], V[1]), t.x(Z, Z), t.x(Z, W), t.x(W, W),
                           t.x(Z, U), t.x(W, U), t.x(U, U), t.x(V[2], V[2]))
                    for l, value in enumerate(sig):
                        self.truth[(dest, n), k, l] += factor*value
        self.edge_energies()
        for key, p in self.pairs.items():
            self.bank.assign(p.r, freq[key])
            for i, row in enumerate(p.g):
                for j, term in enumerate(row):
                    self.bank.assign(term, grams[key, i, j])
            if p.edges:
                self.bank.assign(self.energy[p.counts], energy[p.counts])

    def split(self, vals, keys, label):
        # Note 31's available-neighbour bound uses the size of colour 1.
        dest, counts = label
        if dest == 1:
            keys = [k for k in keys if k <= self.context_sizes[1]-counts[1][0]]
        assert keys
        for k, v in super().split(vals, keys, label):
            for l, form in enumerate(v):
                if k != keys[-1]:
                    self.bank.assign(form, self.truth[label, k, l])
                self.splits[label, k, l] = form
            yield k, v

    def available(self):
        """Check the available-subset bound only for genuinely distinct lists."""
        t = self.bank.data
        for a, b in ((1, 2), (2, 1)):
            lists = {frozenset(t.E[z].intersection(self.C[a])) for z in self.C[b]}
            if len(lists) < len(self.C[b]):
                continue
            degrees = {len(row) for row in lists}
            for p in self.rows(0):
                unused = self.context_sizes[a]-sum(p.counts[a])
                assert p.counts[b][2] <= sum(comb(unused, k) for k in degrees)

    def direct_groups(self, d, dest):
        """Recompute every leading vector and sum of partners from the Gram."""
        t = self.bank.data
        profiles = [(p.colours, p.edges, p.counts) for p in self.rows(dest, d)]
        size = 6+len(profiles)+int(dest == 0)
        gram = [[0]*size for _ in range(size)]
        factor = t.one//(t.unit*len(self.C[0]))
        for i in self.C[0]:
            cells = [t.E[i].intersection(g) for g in self.C[1:]]
            if tuple(map(len, cells)) != d:
                continue
            u = [t.vec([t.state]), t.vec([i])]
            u += [t.vec(T) for T in cells] + [t.vec(T, i) for T in cells]
            partners = defaultdict(list)
            for j in self.C[dest]:
                if i != j:
                    partners[self.partners[i, j]].append(j)
            u += [t.vec(partners[p]) for p in profiles]
            if dest == 0:
                u.append(t.vec([i]))
            for a, v in enumerate(u):
                for b, w in enumerate(u):
                    gram[a][b] += factor*t.x(v, w)
        return gram

    def equations(self, views):
        # Match the independently observed tables across the six views.
        self.available()
        a, b, c = self.order
        exchanged = views[a, c, b]
        for (roots, edges, _), p in self.pairs.items():
            for flip, swap, view in [(1, 0, self if roots[1] == 0 else views[b, a, c]),
                                     (0, 1, exchanged)]:
                if swap and roots[1] != 0:
                    continue
                q = p.renamed(flip, swap)
                self.identify(view.pairs[roots, edges, q.counts], q)
        degrees = sorted({p.degree() for p in self.pairs.values()})
        for dest, edge in [(1, True), (1, False), (0, False)]:
            table = {p.counts: (p.r, p.g, p.cells) for p in self.rows(dest)
                     if bool(p.edges) == edge}
            self.match((0, dest), ((0, 1),) if edge else (), table)
            if dest == 0:
                start = len(self.blocks)
                System.bessel(self, table, degrees)
        swapped = {}
        for r, d in enumerate(degrees):
            self.grouped(d)
            for dest, block in enumerate(self.blocks[-2:]):
                direct = self.direct_groups(d, dest)
                assert [[self.bank.evaluate(x) for x in row] for row in block] == direct
                if dest == 0:
                    idx = [j for j in range(len(direct)) if j not in (4, 5)]
                    smaller = [[direct[i][j] for j in idx] for i in idx]
                    assert [[self.bank.evaluate(x) for x in row]
                            for row in self.blocks[start+r]] == smaller
            self.sum_projections(d)
            for dest, a in [(0, 1), (0, 2), (1, 2)]:
                for mask in (1, 3):
                    self.through_cell(dest, a, d, mask, swapped, exchanged)
        assert self.truth.keys() <= self.splits.keys()
        for key, form in self.splits.items():
            assert self.bank.evaluate(form) == self.truth[key]


def audit(sizes, G):
    """Check all equations, scalar inequalities and PSD blocks on an integer Gram."""
    if not __debug__:
        raise RuntimeError('Run without -O so identity assertions are checked')
    t = Data(sizes, G)
    bank = Named(t)
    bank.exchange()
    views = {order: View(bank, order) for order in permutations(range(3))}
    for v in views.values():
        v.observe()
    for v in views.values():
        v.equations(views)
    bank.draw()
    assert len(bank.values) == len(bank.ids) and bank.values[0] == t.one
    stats = Counter()
    for s in [bank, *views.values()]:
        for idx, row in enumerate(s.eq):
            assert bank.evaluate(row) == 0, (getattr(s, 'order', None), 'eq', idx)
        for idx, row in enumerate(s.pos):
            assert bank.evaluate(row) >= 0, (getattr(s, 'order', None), 'pos', idx)
        for block in s.blocks:
            psd_rank([[bank.evaluate(v) for v in row] for row in block])
        stats.update(equations=len(s.eq), inequalities=len(s.pos), blocks=len(s.blocks))
    low = sum(min(d) <= 2 for d in t.degrees)
    print('sizes', t.sizes, 'rank', t.rank, 'low events', low, 'variables', len(bank.ids),
          'profiles', sum(len(v.pairs) for v in views.values()), dict(stats))
    return t.rank, low


if __name__ == '__main__':
    first = audit(*h33())
    second = audit(*refined_h33())
    assert first == (20, 24)
    assert second == (38, 0)
