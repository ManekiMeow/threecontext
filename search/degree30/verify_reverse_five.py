"""Exact tests on a leaf with five reverse neighbours."""
from itertools import product
from pathlib import Path
import gzip
import json

from model import System, total
from verify_leaf import Leaf, A, B, principal, summed, zeros
from verify import residual


class ReverseFive(Leaf):
    """Refine the three groups of Leaf by separating one additional row."""

    def __init__(self, mode):
        System.__init__(self)
        self.degree_two = False
        self.mode = mode
        self.linked = mode in ('linked_a', 'linked_b')
        self.side = A if mode.endswith('_a') else B
        self.limit = 5 if self.linked == (self.side == A) else 6
        self.sizes = (1, 3, 1, 5) if self.linked else (1, 4, 1, 4)
        self.neighbours = (1, 2) if self.linked else (1,)
        self.mass_c = [self.var('mass', i) for i in range(4)]
        x = self.mass_c[0]
        self.pos.extend([44*x - 3*self.one, 9*self.one - 25*x])
        self.eq.append(total(self.mass_c) - 9*self.one)
        for t, size in zip(self.mass_c, self.sizes):
            self.pos.extend([size*self.one - t, 44*t - 3*size*self.one])
        self.tables = [self.table(y) for y in (A, B)]
        self.pairs = {}
        for i, j in product(range(4), repeat=2):
            if i < j or (i == j and self.sizes[i] > 1):
                self.pairs[i, j] = self.group(i, j)
        self.aggregate()
        self.eq = [row for row in self.eq if any(row.values())]
        self.pos = [row for row in self.pos if any(row.values())]

    def table(self, y):
        """Moments of a middle event grouped by its four degrees into C."""
        table = {}
        for d in product(*(range(v+1) for v in self.sizes)):
            if not 1 <= sum(d) <= 8:
                continue
            if y == A and (d == (1,0,0,0) or (any(d[j] for j in self.neighbours) and not d[0])):
                continue
            if y == B and (d[0] and d != (1, self.sizes[1], int(self.linked), 0)):
                continue

            def var(*key):
                return self.var('middle', y, d, *key)

            # H sums the Gram matrices of the projections of the group sums.
            h = zeros(4)
            active = [i for i in range(4) if d[i]]
            for i in active:
                for j in active:
                    if i >= j:
                        h[i][j] = h[j][i] = var(i, j)
            if len(active) > 1:
                self.blocks.append(principal(h, active))
            w = [total(row) for row in h]
            t = total(w)
            e = [h[i][i] if d[i] < 2 else var('energy', i) for i in range(4)]
            for i in active:
                if d[i] > 1:
                    self.pos.append(d[i]*e[i] - h[i][i])
            count = self.one if y == B and d[0] else var('count')
            self.pos.extend([count - t, 44*t - 3*count, count - total(e)])
            if sum(d) == 1:
                self.pos.append(9*count - 25*t)
            if sum(d) == 2:
                self.pos.append(14*count - 15*t)
            table[d] = count, t, w, e, h
        self.eq.append(total(row[0] for row in table.values()) - 10*self.one)
        for i in range(4):
            self.eq.append(total(row[2][i] for row in table.values()) - self.mass_c[i])
        if y == A:
            m = total(row[0] for d, row in table.items() if d[0])
            self.pos.extend([m - 7*self.one,8*self.one-m])
        degree = total(row[0] for d, row in table.items() if d[2])
        if y == self.side:
            self.pos.append(degree - self.limit*self.one)
        return table

    def group(self, i, j):
        """Count each pair entry again through a common or private middle event."""
        delta = int(i == j)
        # Entries 0, 1, 2 encode zero, one or at least two common neighbours.
        a = [2] if i == 0 and j in self.neighbours else [0, 1, 2]
        if i == 0:
            b = [int(j in self.neighbours)]
        elif i == 1 and j in self.neighbours:
            b = [1, 2]
        else:
            b = [0, 1, 2]
        rows = [self.profile(i, j, flags) for flags in product(a, b)]

        def equate(key, value):
            self.eq.append(summed(rows, key) - value)

        ni, nj = self.sizes[i], self.sizes[j]
        equate('r', ni*(nj-delta)*self.one)
        equate(('v', 0), (nj-delta)*self.mass_c[i])
        if i != j:
            equate(('v', 1), ni*self.mass_c[j])
        for y, table in enumerate(self.tables):
            def via(term):
                return total(term(d, *row) for d, row in table.items())

            equate((y, 'count'), via(lambda d,z,t,w,e,h: d[i]*(d[j]-delta)*z))
            equate((y, 'T'), via(lambda d,z,t,w,e,h: d[i]*(d[j]-delta)*t))
            equate((y, 'h'), via(lambda d,z,t,w,e,h: h[i][j] - delta*e[i]))
            for k, u, v in [(0, i, j)] + ([(1, j, i)] if i != j else []):
                equate((y,k,'W'), via(lambda d,z,t,w,e,h: (d[v]-delta)*w[u]))
                equate((y,k,'F'), via(lambda d,z,t,w,e,h: (d[v]-delta)*e[u]))
                equate((y,k,'E'), via(lambda d,z,t,w,e,h: (self.sizes[v]-d[v])*e[u]))
                equate((y,k,'S'), via(lambda d,z,t,w,e,h: (self.sizes[v]-d[v])*d[u]*t))
        return rows

    def profile(self, i, j, common):
        row = super().profile(i, j, common)
        r = row['r']
        for y, h in enumerate(common):
            if h == 1:
                self.eq.append(row[y, 'count'] - r)
            if h == 2:
                self.pos.append(row[y, 'count'] - 2*r)
        for k, group in enumerate((i,j)):
            if group == 2:
                y = self.side
                self.pos.append(row[y,k,'S'] + row[y,'T'] - (self.limit-1)*r)
            if i and j:
                self.pos.extend([44*row[A,k,'S'] - 3*r, 44*row[B,k,'S'] - 3*r])
        return row

    def aggregate(self):
        """Gram of the state, four group sums and eight vectors per other context."""
        g = zeros(21)

        def put(i, j, value):
            g[i][j] = g[j][i] = value

        def ref(y, i, kind):
            return 5 + 8*y + 2*i + kind

        put(0, 0, 9*self.one)
        for i in range(4):
            put(0, 1+i, self.mass_c[i])
            put(1+i, 1+i, self.mass_c[i])
        for y, table in enumerate(self.tables):
            def via(term):
                return total(term(d, *row) for d, row in table.items())

            for i, j in product(range(4), repeat=2):
                a, b = ref(y, i, 0), ref(y, j, 0)
                put(0, a, via(lambda d,z,t,w,e,h: d[i]*t))
                put(0, a+1, self.mass_c[i])
                put(1+j, a, via(lambda d,z,t,w,e,h: d[i]*w[j]))
                put(1+j, a+1, via(lambda d,z,t,w,e,h: h[i][j]))
                put(a, b, via(lambda d,z,t,w,e,h: d[i]*d[j]*t))
                put(a, b+1, via(lambda d,z,t,w,e,h: d[i]*w[j]))
                put(a+1, b+1, via(lambda d,z,t,w,e,h: h[i][j]))
        for (i, j), rows in self.pairs.items():
            for u, v in product((0, 1), repeat=2):
                put(ref(A,i,u), ref(B,j,v), summed(rows, ('z',0,u,v)))
                put(ref(A,j,u), ref(B,i,v), summed(rows, ('z',1,u,v)))
        for row in g:
            for indices in [(1,2,3,4), (6,8,10,12), (14,16,18,20)]:
                self.eq.append(total(row[j] for j in indices) - row[0])
        self.blocks.append(principal(g, [j for j in range(21) if j not in (4,12,20)]))


FILE = Path(__file__).with_name('reverse_five.json.gz')


def check(mode, cert):
    problem = ReverseFive(mode)
    constant, remainder = residual(problem, cert)
    # At most 5² ordered pairs per class, with contributions bounded by nine.
    upper = constant + 225*sum(abs(v) for v in remainder.values())
    if upper >= 0:
        raise ValueError('No strict separation')
    print(f"{mode}  variables={len(problem.ids)}  blocks={len(problem.blocks)}  bound={upper}")


if __name__ == '__main__':
    with gzip.open(FILE, 'rt') as source:
        table = json.load(source)
    for mode in ('linked_a', 'linked_b', 'other_a', 'other_b'):
        check(mode, table[mode])
