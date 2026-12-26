"""An event seeing (7,2) cannot have a leaf among its two neighbours.

The vector names are () for the state, (i,) for f_i and (i,j) for
P_j f_i. Negative j denotes a whole context, -1 for A, -2 for B,
-3 for C. The six fixed labels are x, D1, D2, U1, U2, U3 in this
order. Label 6 denotes one additional vertex.
"""
from functools import lru_cache
from itertools import combinations
import gzip
import json
from pathlib import Path

from model import Form, System, total
from verify import verify


FILE = Path(__file__).with_name("seven_leaf.json.gz")
FIXED = ((0,), (3, 4, 5), (1, 2))
CONTEXTS = (0, 2, 2, 1, 1, 1)
N = 6


class Local(System):
    # Subclasses may use different symmetries of the six fixed vertices.
    swap = (4, 5)
    all_blocks = False

    def __init__(self, full, double):
        super().__init__()
        self.edges = {(0, 1), (0, 2), (1, 3), (2, 4), (2, 5)}
        if full:
            self.edges.add((2, 3))
        self.base = [()] + [(i,) for i in range(N)]
        self.base.extend((i, -1-c) for i in range(N) for c in range(3)
                         if CONTEXTS[i] != c)
        for i, j in sorted(self.edges):
            self.base.extend([(i, j), (j, i)])
        self.g = self.gram(None, ())
        for c in range(3):
            self.extend(c)
        mass = total(self.g((i,), ()) for i in FIXED[2])
        variance = self.variance(self.g, FIXED[2], 2)
        bound = 1000*(mass-self.one) + 100*variance
        if double:
            bound.add(self.g((0,), ()), 130)
        self.pos.append(bound - (131 if double else 95)*self.one)
        self.eq = [row for row in self.eq if any(row.values())]

    def patterns(self, c):
        # The neighbours of vertex 6 among the six fixed vertices.
        if c == 1:
            yield (0,)
            return
        free = range(1, N) if c == 0 else FIXED[1]
        for k in range(len(free)+1):
            for subset in combinations(free, k):
                if not any(e in self.edges for e in combinations(subset, 2)):
                    yield subset

    # Subclasses may display more fixed labels, with their own lists
    # of (label, context) pairs having no unlisted contacts.
    fixed = FIXED
    contexts = CONTEXTS
    closed = {(0, 2), (1, 1), (2, 1)}
    mass_caps = {}
    containment = True
    projected_zeros = False

    def extend(self, c):
        FIXED, CONTEXTS, N = self.fixed, self.contexts, len(self.contexts)
        gs = [self.gram(c, pat) for pat in self.patterns(c)]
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
        FIXED, CONTEXTS, N = self.fixed, self.contexts, len(self.contexts)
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
                return (j, a) not in self.closed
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

        def name(v, w, swap):
            def label(i):
                return sum(self.swap)-i if swap and i in self.swap else i
            shape = tuple(sorted(map(label, pat)))
            a, b = tuple(map(label, v)), tuple(map(label, w))
            if len(a) < len(b):
                a, b = b, a
            if len(a) == 2 and len(b) == 1 and a[0] > b[0]:
                a, b = (b[0], a[1]), (a[0],)
            return shape, min(a, b), max(a, b)

        def var(v, w):
            return self.var(c, *min(name(v, w, False), name(v, w, True)))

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
            if i in self.mass_caps:
                num, den = self.mass_caps[i]
                self.pos.append(num*weight - den*p)
            if i == N and c == 0:
                self.pos.append(p+g((0,), ())-weight)
                if self.containment and not any(j in FIXED[1] for j in pat):
                    self.pos.append(8*weight-5*p-5*g((0,), ()))
            for a in range(3):
                if a == col or possible(i, -1-a):
                    continue
                for w in base:
                    self.eq.append(g((i, -1-a), w)-total(g((i, j), w) for j in cells[a]))
                self.eq.append(p-total(g((i,), (j,)) for j in cells[a]))
        for w in base:
            if w and all(j >= 0 for j in support(w)):
                self.eq.append(g((), w)-total(g((j,), w) for j in support(w)))
        for fixed in FIXED[1:]:
            self.pos.append(total(g((i,), ()) for i in fixed)-(len(fixed)-1)*weight)
        for a, fixed in enumerate(cells):
            self.pos.append(self.variance(g, fixed, a))
        # Under the swap, one representative per orbit suffices.
        if self.all_blocks or self.swap[1] not in pat or self.swap[0] in pat:
            cols = [v for v in base if len(v) < 2 or
                    (possible(*v) and (not extra or v[1] < 0 or N in v))]
            self.blocks.append([[g(v, w) for v in cols] for w in cols])
        return g


class Pair(System):
    """Two rows of W sharing zero or at least two A-neighbours."""
    def __init__(self, double):
        super().__init__()
        # 0 psi, 1,2 two rows, 3 sum of six others, 4..6 and
        # 7..9 the A- and B-projections, 10 common-neighbour sum,
        # 11,12 projections of the pair onto common neighbours, 13 f_x.
        g = [[9*self.one if i == j == 0 else self.var(min(i, j), max(i, j))
              for i in range(14)] for j in range(14)]
        self.blocks.append(g)
        self.eq.extend([g[1][2], g[1][3], g[2][3], g[4][7], g[5][8],
                        g[10][10]-g[0][10], g[13][13]-g[0][13],
                        *g[13][10:13], g[4][5]-g[11][12]])
        for i in (1, 2, 3):
            self.eq.extend([g[0][i+3]-g[0][i], g[0][i+6]-g[0][i],
                            g[i][i]-g[0][i], g[i][13], g[i+3][13],
                            g[i][10]-g[i+3][10]])
            for j in (1, 2, 3):
                for k in (3, 6):
                    self.eq.append(g[i+k][j+k]-g[i+k][j])
                if i < 3:
                    self.eq.append(g[i+10][j]-g[i+10][j+3])
                    if j < 3:
                        self.eq.extend([g[i+10][j]-g[i+10][j+10], g[i+10][j+6]])
            if i < 3:
                self.eq.extend([g[i+6][10], g[i+10][0]-g[i][10],
                                g[i+10][0]-g[i+10][10]])
        if double:
            self.pos.append(g[0][10]+g[0][13]-2*self.one)
        else:
            self.eq.append(g[0][10])
        self.pos.append(5*g[0][3]-8*g[6][9])
        mass = total(g[0][1:4])
        variance = 7*mass-8*total(g[i][j] for i in range(4, 7) for j in range(7, 10))
        bound = 1000*(8*self.one-mass)+100*variance
        if double:
            bound.add(g[0][13], 130)
        self.pos.append((131 if double else 95)*self.one-bound)


def systems():
    for full in (0, 1):
        for double in (0, 1):
            yield f"{full}{double}", Local(full, double)
    for double in (0, 1):
        yield f"s{double}", Pair(double)


if __name__ == "__main__":
    with gzip.open(FILE) as f:
        certificates = json.load(f)
    for key, s in systems():
        verify(s, certificates[key])
