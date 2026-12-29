"""The case of exactly two A-neighbours of u beside a singleton x-b-u.

The context indices 0,1,2 stand for C,B,A, respectively.
The fixed-event labels 0…4 are x,u,b,y,z. Label 5 is one more
event. A vector key (i,j) means f_i projected on event j or,
for negative j, the whole context with index -1-j.
"""
from functools import lru_cache
import gzip
from itertools import combinations_with_replacement
import json
from pathlib import Path

from model import Form, System, total
from verify import residual


FIXED = ((0, 1), (2,), (3, 4))
CONTEXTS = (0, 0, 1, 2, 2)
N = 5
FILE = Path(__file__).with_name("leaf_low.json.gz")


class Local(System):
    def __init__(self, p, q=None, h=None):
        super().__init__()
        self.edges = {(0, 2), (1, 2), (0, 3), (0, 4), (1, 3), (1, 4)}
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
        # When a multiplicity is known, fix every entry on the old labels.
        for c, key, m in [(2, (0,), None if h is None else h-2),
                          (0, (3,), p), (0, (4,), q)]:
            if m is None:
                continue
            for i, j in combinations_with_replacement(self.base, 2):
                self.eq.append(self.gs[c, key](i, j) - m*self.g(i, j))
        self.eq = [q for q in self.eq if any(q.values())]

    @staticmethod
    def patterns(c):
        return [[(), (3,), (4,)],
                [(1,), (3,), (4,), (3, 4)],
                [(0,), (2,)]][c]

    def extend(self, c):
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

    @staticmethod
    def variance(g, known, c):
        # Sum of V_i over the omitted part of a context equals 3psi
        # minus the sum of V_i over the named part.
        w = {(): 3}
        for i in known:
            w[i,] = 1
            for k in range(3):
                if k != c:
                    w[i, -1-k] = -2
        norm = total(t*u*g(v, z) for v, t in w.items() for z, u in w.items())
        mass = g((), ())-total(g((i,), ()) for i in known)
        return (10-len(known))*mass - norm

    def gram(self, c, pat):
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
                return (j, a) not in [(0, 1), (1, 2), (2, 0)]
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

        def var(v, w):
            a, b = v, w
            if len(a) < len(b):
                a, b = b, a
            if len(a) == 2 and len(b) == 1 and a[0] > b[0]:
                a, b = (b[0], a[1]), (a[0],)
            return self.var(c, pat, min(a, b), max(a, b))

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
                self.pos.extend([14*weight-15*p, p+g((0,), ())-weight])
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
        for fixed in FIXED:
            self.pos.append(total(g((i,), ()) for i in fixed)-(len(fixed)-1)*weight)
        for a, fixed in enumerate(cells):
            self.pos.append(self.variance(g, fixed, a))
        cols = [v for v in base if len(v) < 2 or
                (possible(*v) and (not extra or v[1] < 0 or N in v))]
        self.blocks.append([[g(v, w) for v in cols] for w in cols])
        return g


def cases():
    for p in (0, 1, 3, 4, 5, 6):
        yield (p,)
    for h in range(5, 9):
        yield 2, 2, h


def check():
    with gzip.open(FILE, 'rt') as stream:
        data = json.load(stream)
    for case, cert in zip(cases(), data, strict=True):
        model = Local(*case)
        c, remainder = residual(model, cert)
        upper = c + 81 * sum(abs(v) for v in remainder.values())
        if upper >= 0:
            raise ValueError(f'No separation for {case}')
        print(case, len(model.ids), len(model.blocks), upper)


if __name__ == '__main__':
    check()
