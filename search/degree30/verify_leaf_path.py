"""Three incidence types on T and R for a reverse-two singleton.

The contexts 0,1,2 stand for C,B,A. Event labels 0,1,2 are
x,u,b, labels 3,4 are T, 5,6 are R and 7 marks one more
event. A vector key (i,j) means f_i projected on event j or,
for negative j, the whole context with index -1-j.
"""
from functools import lru_cache
import gzip
from itertools import combinations, permutations, product
import json
from pathlib import Path

from model import Form, System, total
from verify import residual


from verify_leaf_four import LeafFour, bb, inner, pairs, psi, tag
from verify_leaf_low import Local as Low


T, R = (3, 4), (5, 6)
FIXED = ((0, 1), (2, *R), T)
CONTEXTS = (0, 0, 1, 2, 2, 1, 1)
N = 7
FILE = Path(__file__).with_name('leaf_path.json.gz')
GRAPHS = {
    'matching': {(3, 5), (4, 6)},
    'path': {(3, 5), (3, 6), (4, 6)},
    'complete': set(product(T, R)),
}


class Local(System):
    width, fixed, contexts = N, FIXED, CONTEXTS
    projected_zeros = False

    def __init__(self, cross):
        super().__init__()
        self.edges = {(0, 2), (1, 2), (0, 3), (0, 4), (1, 5), (1, 6)} | cross
        self.sym = [t+r for t in permutations(T) for r in permutations(R)
                    if {(t[i-3], r[j-5]) for i, j in cross} == cross]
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
        # L has size three.
        for i, j in pairs(self.base):
            self.eq.append(self.gs[2, (0, 1)](i, j) - 3*self.g(i, j))

        def count(indices, sides):
            return total(g((), ()) for (c, pat), g in self.gs.items()
                         if c in sides and set(indices) <= set(pat))
        for i in R+T:
            self.pos.append(count([i], [0])-9*self.one)
            d = sum(i in e for e in self.edges)
            self.pos.append((9-d)*9*self.one-count([i], range(3)))
        for i, j in product(T, R):
            if (i, j) not in cross:
                self.pos.append(count([i, j], [0])-9*self.one)
        self.eq = [q for q in self.eq if any(q.values())]

    def patterns(self, c):
        def subsets(group):
            return [q for n in range(3) for q in combinations(group, n)]
        if c == 2:
            return [(0, 1)]+[(2, *p) for p in subsets(R)]
        if c == 1:
            return subsets(T)
        return [t+r for k in range(3) for p in range(3)
                for t in combinations(T, k) for r in combinations(R, p)
                if self.edges.isdisjoint(product(t, r))]

    def extend(self, c):
        N, FIXED, CONTEXTS = self.width, self.fixed, self.contexts
        gs = [self.gs[c, pat] for pat in self.patterns(c)]
        g, old = self.g, FIXED[c]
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
                if CONTEXTS[j] == c:
                    continue
                self.eq.append(total(h((j, N), v) for h in gs)
                               + total(g((j, i), v) for i in old) - g((j, -1-c), v))
                self.eq.append(total(h((N, j), v) for h in gs)
                               + total(g((i, j), v) for i in old) - g((j,), v))

    def gram(self, c, pat):
        N, FIXED, CONTEXTS = self.width, self.fixed, self.contexts
        extra = c is not None
        colours = CONTEXTS + ((c,) if extra else ())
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
                return (j, a) not in [(0, 1), (1, 1), (2, 0)]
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
                if self.projected_zeros:
                    for a, b in [(v[1], j), (w[1], i)]:
                        if a >= 0 and a != b and possible(a, b):
                            return Form()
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
            if col == 1 and i != 2:
                self.pos.append(1000*p-292*weight)
            for a in range(3):
                if a == col or possible(i, -1-a):
                    continue
                for w in base:
                    self.eq.append(g((i, -1-a), w)-total(g((i, j), w) for j in cells[a]))
                self.eq.append(p-total(g((i,), (j,)) for j in cells[a]))
        for w in base:
            if w and all(j >= 0 for j in support(w)):
                self.eq.append(g((), w)-total(g((j,), w) for j in support(w)))
        for fixed in FIXED:
            self.pos.append(total(g((i,), ()) for i in fixed)-(len(fixed)-1)*weight)
        for a, fixed in enumerate(cells):
            self.pos.append(Low.variance(g, fixed, a))
        if pat == key:
            cols = [v for v in base if len(v) < 2 or
                    (possible(*v) and (not extra or v[1] < 0 or N in v))]
            self.blocks.append([[g(v, w) for v in cols] for w in cols])
        return g


def append(model, local):
    offset = len(model.ids)-1
    for i, key in enumerate(local.ids):
        if i:
            model.ids['extra', *key] = offset+i

    def lift(f):
        return Form({(i+offset if i else 0): v for i, v in f.items()})

    model.eq.extend(map(lift, local.eq))
    model.pos.extend(map(lift, local.pos))
    model.blocks.extend([[[lift(f) for f in row] for row in b] for b in local.blocks])
    return lift


def common(pat):
    """Corresponding linear combinations in the two models for v in V."""
    lab = [([psi], [()]), ([tag(1)], [(0,)]), ([tag(2)], [(1,)]),
           ([tag(3)], [(N,)]), ([bb], [(2,)]),
           ([(0, 0, 1)], [(0, 2)]), ([(0, 0, 2)], [(1, 2)]),
           ([(3, i, 2) for i in [0, 1]], [(1, -3)]),
           ([(g, i, 1) for g in [3, 4] for i in [0, 1]], [(0, -3)]),
           ([(5, i, 5) for i in [0, 1]], [(2, -3)]),
           ([(g, 1, 3) for g in [3, 4, 5]], [(N, -3)]),
           ([(g, 1, 3) for g in [1, 2]], [(N, -2)])]
    for g, group, k in [(1, R, 1), (4, T, 0)]:
        for flag in [0, 1]:
            cell = [i for i in group if (i in pat) == flag]
            lab.append(([(g, flag, 0)], [(i,) for i in cell]))
            lab.append(([(g, flag, k+1)], [(k, i) for i in cell]))
            if flag:
                lab.append(([(g, flag, 3)], [(N, i) for i in cell]))
    return lab


def problem(name):
    local = Local(GRAPHS[name])
    if name == 'complete':
        return local
    model = LeafFour(3, 2, h=5)
    matches = []
    for r, t in product(range(2), repeat=2):
        vc = [(p, g) for (c, p), g in local.gs.items() if c == 0
              and any(i in R for i in p) == r and any(i in T for i in p) == t]
        rows = [q for q in model.states if q[0][0] == r and q[0][2] == t]
        matches.append((9*total(q[1] for q in rows),
                        total(g((), ()) for p, g in vc)))
        for grp, labels in [(1, R), (4, T)]:
            matches.append((9*total(q[4][grp] for q in rows),
                            total(sum(i in labels for i in p)*g((), ()) for p, g in vc)))
        side = [(common(p), g) for p, g in vc]
        labs = [a for a, _ in side[0][0]]
        for i, j in pairs(range(len(labs))):
            a = total(inner(labs[i], labs[j], q[-1]) for q in rows)
            b = total(inner(m[i][1], m[j][1], g) for m, g in side)
            matches.append((a, b))
    for group, c, key in [(2, 1, None), (3, 2, 0), (5, 2, 2)]:
        mass = total(g((N,), ()) for (a, pat), g in local.gs.items()
                     if a == c and (key is None or key in pat))
        matches.append((model.t[group], mass))
    lift = append(model, local)
    model.eq.extend(a-lift(b) for a, b in matches)
    model.eq = [f for f in model.eq if any(f.values())]
    return model


def check():
    with gzip.open(FILE, 'rt') as stream:
        data = json.load(stream)
    for name in GRAPHS:
        model = problem(name)
        c, remainder = residual(model, data[name])
        upper = c+450*sum(abs(v) for v in remainder.values())
        if upper >= 0:
            raise ValueError(f'No separation for {name}')
        print(name, len(model.ids), len(model.blocks), upper)


if __name__ == '__main__':
    check()
