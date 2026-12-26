"""Column and row restrictions at h=5, m=r=3."""
import gzip
from itertools import combinations, permutations
import json
from pathlib import Path

from model import System, total
from verify import residual
from verify_leaf_four import LeafFour, inner, pairs
from verify_leaf_path import append
from verify_leaf_triad import CONTEXTS, L, N, Local, common


FILE = Path(__file__).with_name('leaf_cover.json.gz')
CASES = ('P', 'L', 'T', 'R', 'Rcover', '5', '6', '46', '47')


class Left(Local):
    def __init__(self):
        System.__init__(self)
        self.edges = {(i, j) for i in [0, 1] for j in [2, *L]}
        self.sym = list(permutations(L))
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

        for c, pat, n in [(2, (0,), 2), (1, (1,), 3)]:
            for i, j in pairs(self.base):
                self.eq.append(self.gs[c, pat](i, j) - n*self.g(i, j))
        self.eq = [q for q in self.eq if any(q.values())]
        count = total(g((), ()) for (c, pat), g in self.gs.items()
                      if c == 0 and 3 in pat)
        degree = total(g((), ()) for (c, pat), g in self.gs.items()
                       if 3 in pat)
        self.pos.extend([4*self.g((), ())-count, count-self.g((), ()),
                         7*self.g((), ())-degree])


class Right(Local):
    fixed = ((0, 1), (2, 3, 4, 5), ())
    contexts = (0, 0, 1, 1, 1, 1)
    complete = ((0, 1), (1, 1), (2, 0))

    def __init__(self, k=None, p=None, a=None, d=None):
        System.__init__(self)
        self.edges = {(0, 2), (1, 2), (1, 3), (1, 4), (1, 5)}
        self.sym = [q for q in permutations((3, 4, 5)) if k is None or q[0] == 3]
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
        for group, n in [(3, 3), (4, 2), (5, 5)]:
            bank = [g for (c, pat), g in self.gs.items()
                    if c == 2 and self.group(c, pat) == group]
            for i, j in pairs(self.base):
                self.eq.append(total(g(i, j) for g in bank) - n*self.g(i, j))
        self.eq = [q for q in self.eq if any(q.values())]
        if k is not None:
            self.mark(k, p, a, d)
            return
        count = total(g((), ()) for (c, pat), g in self.gs.items()
                      if c == 2 and 0 in pat and 3 in pat)
        degree = total(g((), ()) for (c, pat), g in self.gs.items()
                       if 3 in pat)
        self.pos.extend([count-9*self.one, 72*self.one-degree])

    def mark(self, k, p, a, d):
        for c, pred, n in [(0, lambda pat: 3 in pat, k),
                           (0, bool, p),
                           (2, lambda pat: 3 in pat, a),
                           (2, lambda pat: 0 in pat and 3 in pat, d)]:
            if n is None:
                continue
            bank = [g for (col, pat), g in self.gs.items() if col == c and pred(pat)]
            for i, j in pairs(self.base):
                self.eq.append(total(g(i, j) for g in bank) - n*self.g(i, j))

        def count(c, f):
            return total(g((), ()) for (col, pat), g in self.gs.items()
                         if col == c and f(pat))

        for i in [3, 4]:
            n = count(0, lambda pat: i in pat)
            m = count(2, lambda pat: i in pat)
            t = count(2, lambda pat: 0 in pat and i in pat)
            self.pos.extend([n-18*self.one, 72*self.one-n-m, t-9*self.one])
        self.pos.append(count(0, bool)-54*self.one)
        self.eq = [q for q in self.eq if any(q.values())]

    @staticmethod
    def group(c, pat):
        if c == 1:
            return 2
        return 3 if 1 in pat else 4 if 0 in pat else 5

    @staticmethod
    def patterns(c):
        r = (3, 4, 5)
        if c == 1:
            return [()]
        if c == 0:
            return [p for k in range(4) for p in combinations(r, k)]
        return [(0, 1)]+[(tag, *p) for tag in [0, 2]
                        for k in range(int(tag == 0), 4) for p in combinations(r, k)]


def right_labels(pat):
    # The first thirteen labels are those independent of the chosen triple.
    lab = common(pat)[:13]
    for flag in [0, 1]:
        cell = [i for i in (3, 4, 5) if (i in pat) == flag]
        lab.append(([(1, flag, 0)], [(i,) for i in cell]))
        lab.append(([(1, flag, 2)], [(1, i) for i in cell]))
        if flag:
            lab.append(([(1, flag, 3)], [(N, i) for i in cell]))
    return lab


def problem(name):
    if name.isdigit():
        return Right(*(int(i) if i != '9' else None for i in name))
    model = LeafFour(3, 3, h=5)
    tab = model.tables
    for g, lo, hi in [(1, 1, 6), (2, 2, 7), (3, 1, 4), (4, 1, 6), (5, 1, 7)]:
        model.eq.extend(n for k, (n, H, E) in tab[g].items() if k < lo or k > hi)
    right = name == 'Rcover'
    local = Right() if right else Left()
    triple = 1 if right else 3
    labels = right_labels if right else common
    matches = []
    for hit in [0, 1]:
        vc = [(p, g) for (c, p), g in local.gs.items()
              if c == 0 and bool(p) == hit]
        rows = [q for q in model.states if q[0][int(not right)] == hit]
        matches.append((9*total(q[1] for q in rows),
                        total(g((), ()) for p, g in vc)))
        matches.append((9*total(q[4][triple] for q in rows),
                        total(len(p)*g((), ()) for p, g in vc)))
        side = [(labels(p), g) for p, g in vc]
        labs = [a for a, _ in side[0][0]]
        for i, j in pairs(range(len(labs))):
            a = total(inner(labs[i], labs[j], q[-1]) for q in rows)
            b = total(inner(m[i][1], m[j][1], g) for m, g in side)
            matches.append((a, b))

    if right:
        for group in [2, 3, 4, 5]:
            mass = total(g((N,), ()) for (c, pat), g in local.gs.items()
                         if c and local.group(c, pat) == group)
            matches.append((model.t[group], mass))
    else:
        for group, c, key, incl in [(2, 1, 1, 0), (1, 1, 1, 1),
                                     (4, 2, 0, 1), (5, 2, 2, 1)]:
            mass = total(g((N,), ()) for (a, pat), g in local.gs.items()
                         if a == c and (key in pat) == incl)
            matches.append((model.t[group], mass))
    lift = append(model, local)
    model.eq.extend(a-lift(b) for a, b in matches)
    model.eq = [f for f in model.eq if any(f.values())]

    ell = total(q[1] for q in model.states if q[0][1])
    if name == 'P':
        model.pos.append(tab[5][1][0]-model.one)
    if name == 'L':
        model.pos.append(4*model.one-ell)
    if name in ('T', 'R'):
        model.eq.append(tab[5][1][0])
        model.pos.append(ell-5*model.one)
        group = 4 if name == 'T' else 1
        model.pos.append(tab[group][1][0]-model.one)
    if right:
        model.eq.extend(tab[g][1][0] for g in (4, 1, 5))
        model.pos.append(ell-5*model.one)
        p = total(q[1] for q in model.states if q[0][0])
        model.pos.append(5*model.one-p)
    return model


def check():
    with gzip.open(FILE, 'rt') as stream:
        data = json.load(stream)
    for name in CASES:
        model = problem(name)
        c, remainder = residual(model, data[name])
        upper = c+450*sum(abs(v) for v in remainder.values())
        if upper >= 0:
            raise ValueError(f'No separation for {name}')
        print(name, len(model.ids), len(model.blocks), upper)


if __name__ == '__main__':
    check()
