"""Extend the pair averages to local orthogonal projections.

Projection labels are (root index, context, cell mask). A mask of 1, 2 or 3
means adjacent to the first, second or both roots, respectively.
All moments are unconditional averages, including the profile indicator.
"""
from dataclasses import dataclass
from math import gcd

from model import Form, System, total


@dataclass
class Pair:
    counts: tuple
    colours: tuple
    edges: tuple
    r: Form
    g: list
    cells: list
    projections: dict

    def degree(self, i=0):
        """Degrees ordered by the two other colours."""
        return tuple(n[i] + n[2] + len(self.edges)*int(a == self.colours[1-i])
                     for a, n in enumerate(self.counts) if a != self.colours[i])

    def cell(self, a, mask):
        return 3+self.cells.index((a, mask))

    def neighbours(self, a):
        idx = [j+3 for j, (b, t) in enumerate(self.cells) if b == a and t & 1]
        if self.edges and self.colours[1] == a:
            idx.append(2)
        return idx

    def proj(self, i, a):
        return [v for (k, b, _), v in self.projections.items() if k == i and a == b]

    def inner(self, left, right):
        return total(self.g[i][j] for i in left for j in right)

    def renamed(self, flip, exchange):
        """Swap the two roots, or interchange the two unused context names."""
        def mask(t):
            return 3-t if flip and t != 3 else t
        a = (0, 2, 1) if exchange else (1, 0, 2) if flip and self.colours[1] else (0, 1, 2)
        n = tuple(tuple(self.counts[b][mask(t)-1] for t in (1, 2, 3)) for b in a)
        idx = list(range(len(self.g)))
        if flip:
            idx[1], idx[2] = 2, 1
        g = [[self.g[i][j] for j in idx] for i in idx]
        cells = [(a[b], mask(t)) for b, t in self.cells]
        pr = {(i ^ flip, a[b], mask(t)): v for (i, b, t), v in self.projections.items()}
        return Pair(n, self.colours, self.edges, self.r, g, cells, pr)


class Projected(System):
    def __init__(self):
        super().__init__()
        self.pairs = {}
        self.energy = {}

    def add_projections(self, p):
        """Append P_T f_i for every root i adjacent to the cell T,
        using only colours different from both roots."""
        g, pr = p.g, p.projections
        name = (p.colours, p.edges, p.counts)
        for j, (a, t) in enumerate(p.cells, 3):
            if a in p.colours:
                continue
            for i in (0, 1):
                if not t & (1 << i):
                    continue
                v = len(g)
                energy = self.var(name, 'norm', i, j)
                cross = self.var(name, 'cross', a) if t == 3 else Form()
                row = [g[i+1][j], energy, cross] if i == 0 else [g[i+1][j], cross, energy]
                for k, (b, u) in enumerate(p.cells, 3):
                    if j == k:
                        row.append(g[i+1][j])
                    elif a == b or t & u:
                        row.append(Form())
                    else:
                        row.append(self.var(name, 'entry', v, k))
                for (_, b, u), k in pr.items():
                    if (a, t) == (b, u):
                        row.append(cross)
                    elif a == b or t & u:
                        row.append(Form())
                    else:
                        row.append(self.var(name, 'entry', v, k))
                for k, z in enumerate(row):
                    g[k].append(z)
                g.append(row+[energy])
                pr[i, a, t] = v

    def identify(self, p, q):
        """An automorphism of the two-root data acts on its averaged Gram."""
        order = [0, 1, 2] + [q.cell(*u) for u in p.cells]
        order += [q.projections[u] for u in p.projections]
        for i, x in enumerate(order):
            for j, y in enumerate(order[:i+1]):
                self.eq.append(p.g[i][j] - q.g[x][y])

    def pair_block(self, c, edges, counts):
        """One projected pair, before any size-specific cuts or identification."""
        r, g, cells = super().profile(c, edges, counts)
        p = Pair(counts, c, edges, r, g, cells, {})
        if c[1] == 0 and not sum(n[2] for n in counts):
            for i in (1, 2):
                self.pos.append(10*r - 9*g[0][i] - g[0][3-i])
        self.add_projections(p)  # g is the block already registered by profile()
        return p

    def profile(self, c, edges, counts):
        if c[1] == 0:
            # There must be a length-three path between the roots (Proposition 3.14).
            b, d = counts[1:]
            if not (b[0]*d[1] or b[1]*d[0]):
                return Form(), [[Form() for _ in range(3)] for _ in range(3)], []
        key = (c, edges, counts)
        if key not in self.pairs:
            p = self.pair_block(c, edges, counts)
            self.pairs[key] = p
            for flip in (0, 1):
                for exchange in ((0, 1) if c[1] == 0 else (0,)):
                    q = p.renamed(flip, exchange)
                    k = (c, edges, q.counts)
                    if k in self.pairs:
                        self.identify(self.pairs[k], q)
                    else:
                        self.pairs[k] = q
        p = self.pairs[key]
        return p.r, p.g, p.cells

    def bessel(self, table, degrees):
        # The enlarged blocks are built after processing both kinds of pairs.
        pass

    def rows(self, dest, degree=None):
        for p in self.pairs.values():
            if p.colours[1] == dest and (degree is None or p.degree() == degree):
                yield p

    def grouped(self, d):
        """Leading vectors psi, f_i, S_1, S_2, P_1 f_i, P_2 f_i.
        Append grouped events of context 0, then of context 1 in a separate block.
        """
        for dest in (0, 1):
            top = [[Form() for _ in range(6)] for _ in range(6)]
            diag, cols = [], []
            m = self.context_sizes[dest]-int(dest == 0)
            for p in self.rows(dest, d):
                groups = [[0], [1], p.neighbours(1), p.neighbours(2), p.proj(0, 1), p.proj(0, 2)]
                for i, row in enumerate(groups):
                    for j, col in enumerate(groups):
                        top[i][j].add(p.inner(row, col))
                v = [m*p.inner(row, [2]) for row in groups]
                if dest == 1:  # <P_1 f_i,f_j> = <f_i,f_j>
                    v[4] = v[1]
                cols.append(v)
                diag.append(m*p.g[2][2])
            if dest == 0:
                common = top
                cols.append(top[1])
                diag.append(top[1][1])
            else:
                for i in (0, 1, 2, 3, 5):
                    for j in (0, 1, 2, 3, 5):
                        self.eq.append(top[i][j] - common[i][j])
            for i in range(6):
                self.eq.append(common[i][0] - total(col[i] for col in cols))
            block = [row + [v[i] for v in cols] for i, row in enumerate(common)]
            for j, v in enumerate(cols):
                block.append(v + [q if i == j else Form() for i, q in enumerate(diag)])
            self.blocks.append(block)

    def sum_projections(self, d):
        # For a != b in {1,2}, sum P_b f_j over j in context 0 other than i.
        for a, b in ((1, 2), (2, 1)):
            for use_projection in (False, True):
                eq = Form()
                for p in self.rows(0, d):
                    idx = p.proj(0, a) if use_projection else p.neighbours(a)
                    eq.add(p.inner(idx, p.proj(1, b)), self.context_sizes[0]-1)
                    eq.add(p.inner(idx, [0]), -1)
                self.eq.append(eq)

    def edge_totals(self, dest, d, mask):
        """Sum over i~z first. Classify z by its degree towards j."""
        # Picture i,z lying in colours 0,1. The original partner j is now
        # in colour 0 (dest=0) or 2 (dest=1).
        nz = self.context_sizes[1]
        nj = self.context_sizes[0 if dest == 0 else 2]
        totals = {}
        for p in self.rows(1, d):
            if not p.edges:
                continue
            g = p.g
            e = self.energy[p.counts]
            k = p.degree(1)[dest]  # z has neighbours of colours 0 and 2
            n = k - int(dest == 0) if mask == 3 else nj-k
            out = totals.setdefault(k, [Form() for _ in range(7)])
            for j, v in enumerate([p.r, g[1][1], g[2][2], g[1][2], e]):
                out[j].add(v, nz*n)
            if mask == 3:
                out[5].add(g[2][2], nz)
                out[6].add(g[1][2], nz)
                if dest == 0:
                    out[5].add(g[1][2], -nz)
                    out[6].add(e, -nz)
        return totals

    def split(self, vals, keys, label):
        """Contributions of common cell members with each reverse degree k."""
        rem = vals[:]
        for k in keys:
            if k == keys[-1]:
                v = rem
            else:
                v = [self.var('through', label, k, i) for i in range(9)]
                rem = [x-y for x, y in zip(rem, v)]
            self.pos.append(v[0])
            for i in (1, 2, 8):
                self.mass(v[i], v[0])
            self.pos.extend([v[1]-v[4], v[8]-v[7]])
            self.blocks.append([[v[2], v[3], v[5]], [v[3], v[4], v[6]], [v[5], v[6], v[7]]])
            yield k, v

    def through_cell(self, dest, a, d, mask, swapped, exchanged=None):
        """Double count triples (i,j,z) with z in the specified cell of colour a."""
        # For named contexts, use the actual table with colours 1,2
        # exchanged when the middle vertex is in colour 2.
        source = self if a == 1 or exchanged is None else exchanged
        out = source.edge_totals(dest, d if a == 1 else d[::-1], mask)
        # Split common cells by the reverse degree. For dest=0 one colour
        # suffices when averaged. Named controls also check the exchanged view.
        split = mask == 3 and a == (1 if dest == 0 else 2)
        groups = out if split else {0: [total(v[j] for v in out.values()) for j in range(7)]}
        for p in self.rows(dest, d):
            if (a, mask) not in p.cells:
                continue
            n = p.counts[a][mask-1]
            g = p.g
            j = p.cell(a, mask)
            u = p.projections[0, a, mask]
            vals = [n*p.r, n*g[1][1], g[j][j], g[1][j], g[u][u]]
            if mask == 3:
                v = p.projections[1, a, mask]
                vals += [g[2][j], g[u][v], g[v][v], n*g[2][2]]
            if split:
                parts = self.split(vals, sorted(groups), (dest, p.counts))
            else:
                parts = [(0, vals)]
            for k, w in parts:
                for i, x in enumerate(w[:7]):
                    groups[k][i].add(x, -(self.context_sizes[dest]-int(dest == 0)))
                if dest == 0 and a == 1 and mask == 3:
                    rev = tuple((r, l, m) for l, r, m in p.counts)
                    swapped[p.counts, k] = w
                    if (rev, k) in swapped:
                        rev_w = swapped[rev, k]
                        for x, idx in zip(w, [0, 8, 2, 5, 7, 3, 6, 4, 1]):
                            self.eq.append(x - rev_w[idx])
        for v in groups.values():
            self.eq.extend(v)

    def edge_energies(self):
        for p in self.rows(1):
            if p.edges:
                e = self.var('energy', p.counts)
                self.energy[p.counts] = e
                self.blocks.append([[p.g[2][2], p.g[1][2]], [p.g[1][2], e]])
                self.pos.append(p.g[1][1]-e)

    def build(self, degrees, min_edges=0):
        super().build(degrees, min_edges)
        self.edge_energies()
        swapped = {}
        for d in degrees:
            self.grouped(d)
            self.sum_projections(d)
            for dest, a in [(0, 1), (0, 2), (1, 2)]:
                for mask in (1, 3):
                    self.through_cell(dest, a, d, mask, swapped)
        # Discard zero and proportional equations.
        unique = {}
        for row in self.eq:
            items = sorted((i, v) for i, v in row.items() if v)
            if items:
                factor = gcd(*(v for _, v in items)) * (1 if items[0][1] > 0 else -1)
                unique[tuple((i, v//factor) for i, v in items)] = row
        self.eq = list(unique.values())
