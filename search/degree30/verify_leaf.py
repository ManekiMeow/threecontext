"""Exact certificates for the neighbour of a leaf and three degree-two rows."""
import gzip
import json
from itertools import product
from pathlib import Path

from model import Form, System, total
from verify import residual

FILE = Path(__file__).with_name('leaf.json.gz')
ZERO = Form()
A, B = 0, 1


def zeros(n):
    return [[ZERO for _ in range(n)] for _ in range(n)]


def principal(matrix, indices):
    return [[matrix[i][j] for j in indices] for i in indices]


def summed(rows, key):
    return total(row[key] for row in rows)


class Leaf(System):
    """Use a singleton x, a distinguished group of n other rows and the rest.

    In the main proof the group consists of the other neighbours of b.
    With degree_two=True it consists of three rows of degree two into B.
    """

    def __init__(self, n, degree_two=False):
        super().__init__()
        self.degree_two = degree_two
        self.sizes = (1, n, 9-n)
        self.mass_c = [self.var('mass', i) for i in range(3)]
        a = self.mass_c[0]
        self.pos.extend([44*a - 3*self.one, 9*self.one - 25*a])
        self.eq.append(total(self.mass_c) - 9*self.one)
        for t, size in zip(self.mass_c, self.sizes):
            self.pos.extend([size*self.one - t, 44*t - 3*size*self.one])
        self.tables = [self.table(y) for y in (A, B)]
        self.pairs = {}
        for i, j in [(0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]:
            if i != j or self.sizes[i] > 1:
                self.pairs[i, j] = self.group(i, j)
        self.aggregate()
        self.eq = [row for row in self.eq if any(row.values())]
        self.pos = [row for row in self.pos if any(row.values())]

        # H is the complement in A of the neighbours of b.
        if degree_two:
            table = self.tables[B]
            self.eq.append(total(row[0] for d, row in table.items() if d[0]) - self.one)
            self.eq.append(total(row[0] for d, row in table.items() if d[1]) - 2*n*self.one)
            self.pos.append(14*n*self.one - 15*self.mass_c[1])
            return
        upper = 8 if n == 5 else n+2
        size_h = total(row[0] for d, row in self.tables[A].items() if d[0])
        self.pos.append(upper*self.one - size_h)
        if n == 1:
            size_y = total(row[0] for d, row in self.tables[A].items() if d[1])
            self.eq.append(size_y - 2*self.one)

    def table(self, y):
        """Moments of a middle event grouped by its three degrees into C."""
        table = {}
        for d in product(*(range(v+1) for v in self.sizes)):
            if not 1 <= sum(d) <= 8:
                continue
            if y == A and d == (1, 0, 0):
                continue
            if self.degree_two:
                if y == B and (d[0] + d[1] > 1 or (d[0] and not d[2])):
                    continue
            else:
                if y == A and d[1] and not d[0]:
                    continue
                if y == B and d[0] and d != (1, self.sizes[1], 0):
                    continue

            def var(*key):
                return self.var('middle', y, d, *key)

            # H sums the Gram matrices of the projections of the group sums.
            h = zeros(3)
            active = [i for i in range(3) if d[i]]
            for i in active:
                for j in active:
                    if i >= j:
                        h[i][j] = h[j][i] = var(i, j)
            if len(active) > 1:
                self.blocks.append(principal(h, active))
            w = [total(row) for row in h]
            t = total(w)
            e = [h[i][i] if d[i] < 2 else var('energy', i) for i in range(3)]
            for i in active:
                if d[i] > 1:
                    self.pos.append(d[i]*e[i] - h[i][i])
            count = self.one if y == B and d[0] and not self.degree_two else var('count')
            self.pos.extend([count - t, 44*t - 3*count, count - total(e)])
            table[d] = count, t, w, e, h
        self.eq.append(total(row[0] for row in table.values()) - 10*self.one)
        for i in range(3):
            self.eq.append(total(row[2][i] for row in table.values()) - self.mass_c[i])
        return table

    def group(self, i, j):
        """Count each pair entry again through a common or private middle event."""
        delta = int(i == j)
        a = [1] if (i, j) == (0, 1) else [0, 1]
        b = [int(j == 1)] if i == 0 else ([1] if i == j == 1 else [0, 1])
        if self.degree_two:
            a = [0, 1]
            b = [0] if j == 1 else [0, 1]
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
        """Gram sum for an ordered pair, split by two nonempty-intersection flags."""
        row = {}

        def var(key):
            row[key] = self.var('pair', i, j, common, key)
            return row[key]

        r = var('r')
        t = [var(('v', 0))]
        t.append(t[0] if i == j else var(('v', 1)))
        self.pos.extend([r, r-t[0], r-t[1], t[0]+t[1]-r])
        if i == 0:
            self.pos.extend([44*t[0] - 3*r, 9*r - 25*t[0]])
        else:
            self.pos.append(25*(t[0]+t[1]) - 41*r)
        if not any(common):
            self.pos.extend(9*r - 9*t[k] - t[1-k] for k in (0, 1))

        g = zeros(17)

        def put(u, v, value):
            g[u][v] = g[v][u] = value

        put(0, 0, 9*r)
        active = [0, 1, 2]
        for k in (0, 1):
            put(0, 1+k, t[k])
            put(1+k, 1+k, t[k])

        for y, shared in enumerate(common):
            # Two private cells (sum, projection), one shared cell (sum,
            # projection of the first root, projection of the second).
            base = 3 + 7*y
            c = base + 4
            private = [not (i == 0 and j == 1 and y == B),
                       not (i == 0 and j == 1 and y == A)]
            if self.degree_two:
                private = [not (i == 0 and y == B and shared), True]
            if shared:
                mass, cross = var((y, 'T')), var((y, 'h'))
                if i == 0 and y == B:
                    count = r
                else:
                    count = var((y, 'count'))
                    self.pos.extend([count-r, 7*r-count])
                self.pos.extend([count-mass, mass-count+r])
                put(0, c, mass)
                put(c, c, mass)
                put(c+1, c+2, cross)
                active.extend([c, c+1, c+2])
            else:
                row[y, 'T'] = row[y, 'h'] = mass = count = ZERO
            row[y, 'count'] = count
            for k in (0, 1):
                root, p, q = k+1, base+2*k, c+1+k

                def entry(name):
                    if i == j and k:
                        return row[y, 0, name]
                    return var((y, k, name))

                w = (entry('W') if private[k] else t[k]) if shared else ZERO
                f = entry('F') if shared else ZERO
                s, e = (entry('S'), entry('E')) if private[k] else (ZERO, ZERO)
                for name, value in zip('WFSE', (w, f, s, e)):
                    row[y, k, name] = value
                if private[k]:
                    active.extend([p, p+1])
                for u, v in [(0, p), (p, p)]:
                    put(u, v, s)
                for u, v in [(0, p+1), (root, p), (p, p+1)]:
                    put(u, v, t[k]-w)
                put(p+1, p+1, e)
                put(root, p+1, e)
                if shared:
                    for u, v in [(0, q), (root, c), (c, q)]:
                        put(u, v, w)
                    put(q, q, f)
                    put(root, q, f)
                    put(3-root, q, cross)
                self.pos.append(8*r-s-mass)
                if self.degree_two and (i, j)[k] == 1 and y == B:
                    self.pos.extend([2*r-s-mass, s+mass-r, 14*r-15*t[k]])
                    if shared:
                        self.pos.append(2*r-count)
            self.pos.append(9*r-mass-row[y,0,'S']-row[y,1,'S'])

        # The only possibly nonzero cross terms are between opposite
        # private cells. Equal group indices permit exchanging the roots.
        for u, v in product((0, 1), repeat=2):
            left = var(('z',0,u,v)) if 3+u in active and 12+v in active else ZERO
            right = left if i == j else (
                var(('z',1,u,v)) if 5+u in active and 10+v in active else ZERO)
            row['z',0,u,v] = left
            row['z',1,u,v] = right
            put(3+u, 12+v, left)
            put(5+u, 10+v, right)
        if i != j:
            self.blocks.append(principal(g, active))
        else:
            # Switch to sums and differences of the two roots' columns.
            fixed, swapped = [0], [(1, 2)]
            for k in (3, 10):
                swapped.extend([(k, k+2), (k+1, k+3)])
                if k+4 in active:
                    fixed.append(k+4)
                    swapped.append((k+5, k+6))
            for sign in (1, -1):
                cols = [[(k, 1)] for k in fixed] if sign == 1 else []
                cols.extend([[(u, 1), (v, sign)] for u, v in swapped])
                self.blocks.append([
                    [total(a*b*g[u][v] for u,a in c for v,b in d)
                     for d in cols] for c in cols])
        return row

    def aggregate(self):
        """Gram of the state, three group sums and six vectors per other context."""
        g = zeros(16)

        def put(i, j, value):
            g[i][j] = g[j][i] = value

        def ref(y, i, kind):
            return 4 + 6*y + 2*i + kind

        put(0, 0, 9*self.one)
        for i in range(3):
            put(0, 1+i, self.mass_c[i])
            put(1+i, 1+i, self.mass_c[i])
        for y, table in enumerate(self.tables):
            def via(term):
                return total(term(d, *row) for d, row in table.items())

            for i, j in product(range(3), repeat=2):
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
            for indices in [(1,2,3), (5,7,9), (11,13,15)]:
                self.eq.append(total(row[j] for j in indices) - row[0])
        self.blocks.append(principal(g, [j for j in range(16) if j not in (3,9,15)]))


def verify(n, cert, degree_two=False):
    problem = Leaf(n, degree_two)
    constant, remainder = residual(problem, cert)
    error = 900*sum(abs(v) for v in remainder.values())
    if constant + error >= 0:
        raise ValueError(f"No strict separation for n={n}")
    label = 'L111' if degree_two else f'n={n}'
    print(f"{label}  variables={len(problem.ids)}  blocks={len(problem.blocks)}  "
          f"bound={constant+error}")


if __name__ == '__main__':
    with gzip.open(FILE, 'rt') as stream:
        certificates = json.load(stream)
    for n in range(1, 6):
        verify(n, certificates[str(n)])
    with gzip.open(FILE.with_name('leaf_three.json.gz'), 'rt') as stream:
        verify(3, json.load(stream), degree_two=True)
