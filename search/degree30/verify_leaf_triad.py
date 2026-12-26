"""Three A-neighbours of u when b sees only x,u.

The contexts 0,1,2 stand for C,B,A. Labels 0,1,2 are
x,u,b, labels 3…5 are L and 6 marks one more event.
As in verify_leaf_path a key (i,j) means f_i projected
on event j or, if j<0, onto the context with index -1-j.
"""
from functools import lru_cache
import gzip
from itertools import combinations, permutations
import json
from pathlib import Path

from model import Form, System, total
from verify import residual
from verify_leaf_four_rows import fix_rows
from verify_leaf_path import append
from verify_leaf_four import LeafFour, bb, inner, pairs, psi, tag
from verify_leaf_low import Local as Low


L = (3, 4, 5)
FIXED = ((0, 1), (2,), L)
CONTEXTS = (0, 0, 1, 2, 2, 2)
N = 6
FILE = Path(__file__).with_name('leaf_triad.json.gz')
CASES = ('4', '5', '6', '74', '73', '72', '84', '83')


class Local(System):
    fixed = FIXED
    contexts = CONTEXTS
    complete = ((0, 1), (1, 2), (2, 0))

    def __init__(self, ell):
        super().__init__()
        self.edges = {(i, j) for i in [0, 1] for j in [2, *L]}
        self.sym = list(permutations(L))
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

        for c, pat, n in [(2, (0,), 2), (1, (1,), 4), (0, (), 8-ell)]:
            for i, j in pairs(self.base):
                self.eq.append(self.gs[c, pat](i, j) - n*self.g(i, j))
        self.eq = [q for q in self.eq if any(q.values())]
        if ell >= 6:
            # Every D-column meets at least three members of V.
            # In particular no D-column can see all of L.
            for i, j in pairs(self.base):
                self.eq.append(self.gs[1, L](i, j))
        for sides, cap in [([0], 5), (range(3), 7)]:
            count = total(g((), ()) for (c, pat), g in self.gs.items()
                          if c in sides and 3 in pat)
            self.pos.append(cap*self.g((), ())-count)

    @staticmethod
    def patterns(c):
        if c == 2:
            return [(0,), (2,)]
        subsets = [pat for n in range(c, c+3) for pat in combinations(L, n)]
        return subsets if c == 0 else [(1,)]+subsets

    def extend(self, c):
        gs = [self.gs[c, pat] for pat in self.patterns(c)]
        g, old = self.g, self.fixed[c]
        size = 10-len(old)
        for i, v in enumerate(self.base):
            for w in self.base[:i+1]:
                self.eq.append(total(h(v, w) for h in gs) - size*g(v, w))
            for a in range(3):
                def vec(j):
                    return (j,) if c == a else (j, -1-a)
                self.eq.append(total(h(vec(N), v) for h in gs)
                               + total(g(vec(j), v) for j in old) - g((), v))
            for j in range(N):
                if self.contexts[j] == c:
                    continue
                self.eq.append(total(h((j, N), v) for h in gs)
                               + total(g((j, i), v) for i in old) - g((j, -1-c), v))
                self.eq.append(total(h((N, j), v) for h in gs)
                               + total(g((i, j), v) for i in old) - g((j,), v))

    def gram(self, c, pat):
        extra = c is not None
        colours = self.contexts + ((c,) if extra else ())
        cells = [tuple(i for i, a in enumerate(colours) if a == b) for b in range(3)]

        def possible(i, j):
            # For nonnegative labels this includes equality. Negative
            # labels denote unknown events in the omitted part.
            if i > j:
                return possible(j, i)
            if i < 0:
                if j < 0:
                    return True
                a = -1-i
                if colours[j] == a:
                    return False
                return (j, a) not in self.complete
            if i == j:
                return True
            return i in pat if j == N else (i, j) in self.edges

        def colour(v):
            return colours[v[-1]] if v[-1] >= 0 else -1-v[-1]

        @lru_cache(None)
        def support(v):
            if len(v) == 1:
                return {v[0]}
            i, target = v
            if target >= 0:
                return {target} if possible(i, target) else set()
            return {j for j in (*cells[colour(v)], target) if possible(i, j)}

        def label(p, i):
            return p[i-3] if 3 <= i < N else i

        def name(v, w, p):
            a, b = [tuple(label(p, i) for i in u) for u in (v, w)]
            if len(a) < len(b):
                a, b = b, a
            if len(a) == 2 and len(b) == 1 and a[0] > b[0]:
                a, b = (b[0], a[1]), (a[0],)
            return min(a, b), max(a, b)

        def shape(p):
            return tuple(sorted(label(p, i) for i in pat))
        key = min(map(shape, self.sym))
        indices = [p for p in self.sym if shape(p) == key]

        def var(v, w):
            return self.var(c, key, *min(name(v, w, p) for p in indices))

        @lru_cache(None)
        def g(v, w):
            if not v:
                v, w = w, v
            if not v:
                return 9*(var((), ()) if extra else self.one)
            if not support(v) or (w and not support(w)):
                return Form()
            if not w:
                if len(v) == 2 and v[1] >= 0:
                    return g((v[0],), (v[1],))
                return var((v[0],), ())
            if len(v) < len(w):
                v, w = w, v
            i, j = v[0], w[0]
            if len(v) == 1:
                if i == j:
                    return var(v, ())
                return var(v, w) if possible(i, j) else Form()
            if not any(possible(a, b) for a in support(v) for b in support(w)):
                return Form()
            if len(w) == 2:
                if colour(v) == colour(w):
                    if v[1] < 0 and w[1] >= 0:
                        return g(w, (i,))
                    return g(v, (j,))
                return Form() if i == j else var(v, w)
            if colour(v) == colours[j]:
                return g((i,), (j,))
            if i != j and possible(i, j):
                return Form()
            return var(v, w)

        base = self.base[:]
        if extra:
            base.extend([(N,)] + [(N, -1-a) for a in range(3) if a != c])
            for i in pat:
                base.extend([(N, i), (i, N)])
        weight = var((), ()) if extra else self.one
        for i, col in enumerate(colours):
            p = g((i,), ())
            self.pos.extend([weight-p, 44*p-3*weight])
            if i == 0:
                self.pos.append(9*weight-25*p)
            if i == 1:
                self.pos.append(p+g((0,), ())-weight)
            if i == 2:
                self.pos.extend([4*g((0,), ())-p, 708*weight-1000*p])
            if i == N and c == 0:
                self.pos.append(p + g((0,), ()) + g((1,), ()) - 2*weight)
            for a in range(3):
                if a == col or possible(i, -1-a):
                    continue
                for w in base:
                    self.eq.append(g((i, -1-a), w)-total(g((i, j), w) for j in cells[a]))
                self.eq.append(p-total(g((i,), (j,)) for j in cells[a]))
        for w in base:
            if w and all(j >= 0 for j in support(w)):
                self.eq.append(g((), w)-total(g((j,), w) for j in support(w)))
        for fixed in self.fixed:
            self.pos.append(total(g((i,), ()) for i in fixed)-(len(fixed)-1)*weight)
        for a, fixed in enumerate(cells):
            self.pos.append(Low.variance(g, fixed, a))
        if pat == key:
            cols = [v for v in base if len(v) < 2 or
                    (possible(*v) and (not extra or v[1] < 0 or N in v))]
            self.blocks.append([[g(v, w) for v in cols] for w in cols])
        return g


def common(pat):
    """Corresponding linear combinations in the two models for v in V."""
    lab = [([psi], [()]), ([tag(1)], [(0,)]), ([tag(2)], [(1,)]),
           ([tag(3)], [(N,)]), ([bb], [(2,)]),
           ([(0, 0, 1)], [(0, 2)]), ([(0, 0, 2)], [(1, 2)]),
           ([(3, i, 2) for i in [0, 1]], [(1, -3)]),
           ([(0, 0, 2)] + [(1, i, 2) for i in [0, 1]], [(1, -2)]),
           ([(g, i, 1) for g in [3, 4] for i in [0, 1]], [(0, -3)]),
           ([(5, i, 5) for i in [0, 1]], [(2, -3)]),
           ([(g, 1, 3) for g in [3, 4, 5]], [(N, -3)]),
           ([(g, 1, 3) for g in [1, 2]], [(N, -2)])]

    for flag in [0, 1]:
        cell = [i for i in L if (i in pat) == flag]
        lab.append(([(3, flag, 0)], [(i,) for i in cell]))
        lab.append(([(3, flag, 1)], [(0, i) for i in cell]))
        lab.append(([(3, flag, 2)], [(1, i) for i in cell]))
        if flag:
            lab.append(([(3, flag, 3)], [(N, i) for i in cell]))
    return lab


def six(ell):
    model = LeafFour(3, 4, h=5)
    tab = model.tables
    for g, lo in [(1, 2), (4, 2), (2, 3)]:
        model.eq.extend(n for k, (n, H, E) in tab[g].items() if k < lo)
    for g in [1, 4]:
        model.eq.extend(n for k, (n, H, E) in tab[g].items() if k >= 5)
    model.eq.append(tab[5][1][0])
    for key, *_ in model.states:
        if not key[0]:
            for k in list(model.ids):
                if k[:4] == ('single', *key):
                    model.eq.append(model.var(*k))
    if ell == 4:
        model.pos.append(4*model.one-total(q[1] for q in model.states if q[0][1]))
    else:
        fix_rows(model, lambda key: key[1], ell)
    model.eq = [f for f in model.eq if any(f.values())]
    if ell > 4:
        model.eq.extend(n for k, (n, H, E) in tab[2].items() if k >= 5)
    return model


def problem(name):
    ell = int(name[0])
    model = six(ell)
    if ell == 4:
        return model
    local = Local(ell)
    matches = []
    for hit in [0, 1]:
        vc = [(p, g) for (c, p), g in local.gs.items()
              if c == 0 and bool(p) == hit]
        rows = [q for q in model.states if q[0][1] == hit]
        matches.append((9*total(q[1] for q in rows),
                        total(g((), ()) for p, g in vc)))
        matches.append((9*total(q[4][3] for q in rows),
                        total(len(p)*g((), ()) for p, g in vc)))
        side = [(common(p), g) for p, g in vc]
        labs = [a for a, _ in side[0][0]]
        for i, j in pairs(range(len(labs))):
            a = total(inner(labs[i], labs[j], q[-1]) for q in rows)
            b = total(inner(m[i][1], m[j][1], g) for m, g in side)
            matches.append((a, b))

    for group, c, key, incl in [(2, 1, 1, 0), (1, 1, 1, 1),
                                 (4, 2, 0, 1), (5, 2, 2, 1)]:
        mass = total(g((N,), ()) for (a, pat), g in local.gs.items()
                     if a == c and (key in pat) == incl)
        matches.append((model.t[group], mass))
    lift = append(model, local)
    model.eq.extend(a-lift(b) for a, b in matches)
    model.eq = [f for f in model.eq if any(f.values())]
    tab = model.tables[3]
    if len(name) == 2 and name[1] in '34':
        p = int(name[1])
        model.pos.append(total(n for k, (n, H, E) in tab.items() if k >= p)
                         - (5-p)*model.one)
    if name == '72':
        model.eq.extend(n for k, (n, H, E) in tab.items() if k >= 5)
        model.pos.append(model.one-total(n for k, (n, H, E) in tab.items() if k >= 3))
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
