"""Counts at one of the three A-neighbours of u beside x→b←u."""
import gzip
import json
from pathlib import Path

from model import System, total
from verify import residual
from verify_leaf_four import pairs
from verify_leaf_triad import L, N, CONTEXTS, Local


FILE = Path(__file__).with_name('leaf_counts.json.gz')


class Count(Local):
    def __init__(self, k):
        System.__init__(self)
        self.edges = {(i, j) for i in [0, 1] for j in [2, *L]}
        self.sym = [(3, 4, 5), (3, 5, 4)]
        self.base = [()] + [(i,) for i in range(N)]
        self.base.extend((i, -1-c) for i in range(N) for c in range(3)
                         if CONTEXTS[i] != c)
        for i, j in sorted(self.edges):
            self.base.extend([(i, j), (j, i)])
        self.g = self.gram(None, ())
        self.gs = {(c, pat): self.gram(c, pat)
                   for c in range(3) for pat in self.patterns(c)}
        for c in range(3):
            self.extend(c)
        bank = [g for (c, pat), g in self.gs.items() if c == 0 and 3 in pat]
        for i, j in pairs(self.base):
            self.eq.append(total(g(i, j) for g in bank) - k*self.g(i, j))
        self.eq = [q for q in self.eq if any(q.values())]


def check():
    with gzip.open(FILE, 'rt') as stream:
        data = json.load(stream)
    for k in [0, 5]:
        model = Count(k)
        c, remainder = residual(model, data[str(k)])
        upper = c+81*sum(abs(v) for v in remainder.values())
        if upper >= 0:
            raise ValueError(f'No separation for {k}')
        print(k, len(model.ids), len(model.blocks), upper)


if __name__ == '__main__':
    check()
