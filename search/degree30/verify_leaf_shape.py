"""One member of T cannot meet the entire triple R."""
import gzip
from itertools import combinations, permutations, product
import json
from pathlib import Path

from model import System, total
from verify import residual
from verify_leaf_four import pairs
from verify_leaf_path import Local


T = (3, 4)
R = (5, 6, 7)
N = 8
FILE = Path(__file__).with_name('leaf_shape.json.gz')
CASES = (('31', None, None), ('32', 5, 2), ('32', 5, 3),
         ('21', 7, 4), ('22', 7, 4), ('21', 5, 4), ('22', 5, 4))
CROSS = {
    '31': ({5, 6, 7}, {7}),
    '32': ({5, 6, 7}, {6, 7}),
    '21': ({5, 6}, {7}),
    '22': ({5, 7}, {6, 7}),
}


class Shape(Local):
    width = N
    fixed = ((0, 1), (2, *R), T)
    contexts = (0, 0, 1, 2, 2, 1, 1, 1)
    projected_zeros = True

    def __init__(self, kind, z, k):
        System.__init__(self)
        self.p = 6 if kind[0] == '3' else 8
        cross = {(a, b) for a, bank in zip(T, CROSS[kind]) for b in bank}
        self.edges = {(0, 2), (1, 2), (0, 3), (0, 4), (1, 5), (1, 6), (1, 7)} | cross
        self.sym = [t+r for t in permutations(T) for r in permutations(R)
                    if {(t[a-3], r[b-5]) for a, b in cross} == cross
                    and (z is None or r[z-5] == z)]
        self.base = [()] + [(i,) for i in range(N)]
        self.base.extend((i, -1-c) for i in range(N) for c in range(3)
                         if self.contexts[i] != c)
        for i, j in sorted(self.edges):
            self.base.extend([(i, j), (j, i)])
        self.g = self.gram(None, ())
        self.gs = {(c, pat): self.gram(c, pat)
                   for c in range(3) for pat in self.patterns(c)}
        for c in range(3):
            self.extend(c)
        self.fix(2, lambda p: 0 in p, 3)
        self.fix(0, lambda p: any(i in p for i in R), self.p)

        def count(indices, sides):
            return total(g((), ()) for (c, pat), g in self.gs.items()
                         if c in sides and set(indices) <= set(pat))
        for i in R+T:
            degree = sum(i in e for e in self.edges)
            self.pos.append((9-degree)*9*self.one-count([i], range(3)))
        for i, j in product(T, R):
            if (i, j) not in cross:
                self.pos.append(count([i, j], [0])-9*self.one)
        for i in T+R:
            n = count([i], [0])
            self.pos.append(n-18*self.one)
            if i in R:
                self.pos.append((27 if self.p == 6 else 36)*self.one-n)
        if k is not None:
            self.fix(0, lambda p: z in p, k)
        self.eq = [q for q in self.eq if any(q.values())]

    def fix(self, c, pred, count):
        bank = [g for (a, pat), g in self.gs.items() if a == c and pred(pat)]
        for i, j in pairs(self.base):
            self.eq.append(total(g(i, j) for g in bank) - count*self.g(i, j))

    def patterns(self, c):
        if c == 2:
            return [(0, 1)]+[(2, *p) for k in range(4) for p in combinations(R, k)]
        if c == 1:
            return [p for k in range(3) for p in combinations(T, k)]
        return [t+r for i in range(3) for j in range(4)
                for t in combinations(T, i) for r in combinations(R, j)
                if self.edges.isdisjoint(product(t, r)) and (r or self.p == 6 and 3 in t)]


def check():
    with gzip.open(FILE, 'rt') as stream:
        data = json.load(stream)
    for case, cert in zip(CASES, data, strict=True):
        model = Shape(*case)
        c, remainder = residual(model, cert)
        upper = c+81*sum(abs(v) for v in remainder.values())
        if upper >= 0:
            raise ValueError(f'No separation for {case}')
        print(case, len(model.ids), len(model.blocks), upper)


if __name__ == '__main__':
    check()
