"""Average over an extra row and project the fixed anchors onto all ten rows."""
from functools import lru_cache
import gzip
from itertools import permutations, product
import json
from pathlib import Path

from model import Form, System, total
from verify import verify
from verify_five_low import equations

ZERO = Form()
CODE = "22"
SUPPORT = (3, 6, 24, 48)
D = range(4)
U = range(6)


def row(i):
    return 3*i+1


def col(j):
    return 3*(5+j)+1


def actions():
    """Swap the paths or reverse either. Indices 13,14,15 belong to w."""
    for order in permutations(range(2)):
        for reverse in product((False,True), repeat=2):
            rows, cols = [], []
            for p, flip in zip(order, reverse):
                step = -1 if flip else 1
                rows.extend(range(2*p,2*p+2)[::step])
                cols.extend(range(3*p,3*p+3)[::step])
            vertices = rows + [4] + [5+j for j in cols]
            yield [0] + [row(i)+a for i in vertices for a in range(3)]


def masks():
    halves = (0, 1, 2, 3, 5, 7)
    return sorted(8*u+v for u in halves for v in halves if u <= v)


class Paths(System):
    def __init__(self):
        super().__init__()
        self.actions = list(actions())
        self.fixed = ([0] + [col(j)+a for j in U for a in (0,1)]
                      + [row(i)+a for i in D for a in (1,2)])
        self.g = {mask:self.local(mask) for mask in masks()}

        # Average f_w, P_w and T_w against invariant sums of anchors.
        groups = [list(map(row, D)), list(map(col, (0,2,3,5))), list(map(col, (1,4)))]
        anchors = [[0]] + [[v+a for v in g] for g in groups for a in (0,1,2)]
        for label in anchors:
            for a in (0,1,2):
                self.eq.append(total(6*g[row(4)+a][v] +
                                     total(g[row(i)+a][v] for i in D) - g[0][v]
                                     for v in label for g in self.g.values()))
        self.eq.append(total(g[0][0] for g in self.g.values()) - 9*self.one)
        self.h = [self.project(mask,g) for mask,g in self.g.items()]
        self.combine()

    def local(self, mask):
        # Use the z vector as in the one-extra-neighbour test, replacing
        # its mass bounds because the number of neighbours now varies.
        names, eqs, bounds, _ = equations(CODE,mask,1)
        def entry(tag):
            return self.var("g",mask,tag) if tag is not None else ZERO

        g = [[entry(tag) for tag in line] for line in names]
        self.blocks.append(g)
        self.eq.extend(total(v*entry(k) for k,v in eq.items()) for eq in eqs)
        self.pos.extend(total(-v*entry(k) for k,v in bound.items()) for bound in bounds[:12])
        state, z = entry("state"), entry("zm")
        mass = total(g[0][col(j)] for j in U)
        self.pos.extend([4*state-9*z, 9*z-max(0,2-mask.bit_count())*state, state-z-mass])
        self.pos.append(13*mass - 5*state -
                        8*total(g[col(j)+1][col(k)+2] for j in U for k in U if j != k))
        return g

    def visible(self, mask, u):
        if not u:
            return True
        i, a = divmod(u-1, 3)
        if i in D:
            return a == 1 or bool(mask & SUPPORT[i])
        return bool(mask >> (i-5) & 1) == (a == 0)

    def project(self, mask, g):
        keep = [u for u in self.fixed if self.visible(mask,u)]
        def h(u,v):
            if u > v:
                return h(v,u)
            if u not in keep or v not in keep:
                return ZERO
            return self.var("h",mask,u,v) if u else g[row(4)][v]
        self.blocks.append([[h(u,v) for v in keep] for u in keep])
        self.pos.append(g[0][0] - 9*total(h(col(j),col(j)) for j in U))
        self.pos.append(g[0][0] - 36*total(h(col(j)+1,col(j)+1) for j in U))
        for a in (1,2):
            self.pos.append(g[0][0] - 36*total(h(row(i)+a,row(i)+a) for i in D))
        return h

    def combine(self):
        def orbit(u,v):
            return min(tuple(sorted((p[u],p[v]))) for p in self.actions)

        @lru_cache(None)
        def base(u,v):
            return total(g[p[u]][p[v]] for p in self.actions for g in self.g.values())

        def projected(i,u,v):
            if v < u:
                return projected(i,v,u)
            if not u:
                return base(row(i),v)
            if not self.visible(SUPPORT[i],u) or not self.visible(SUPPORT[i],v):
                return ZERO
            key = min((p[row(i)],*sorted((p[u],p[v]))) for p in self.actions)
            return self.var("d",key)

        keep = [u for u in self.fixed if self.visible(SUPPORT[0],u)]
        self.blocks.append([[projected(0,u,v) for u in keep] for v in keep])

        @lru_cache(None)
        def whole(u,v):
            return (6*total(h(p[u],p[v]) for p in self.actions for h in self.h)
                    + total(projected(i,u,v) for i in D))

        cols = list(map(col,U))
        for a in self.fixed:
            for b in self.fixed:
                if a > b or orbit(a,b) != (a,b):
                    continue
                if a in cols:
                    self.eq.append(whole(a,b) - base(a+2,b))
                elif b in cols:
                    self.eq.append(whole(a,b) - base(a,b+2))
        rest = [a for a in self.fixed if a and a not in cols]
        self.blocks.append([[base(u,v)-whole(u,v) for u in rest] for v in rest])


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name("two_paths.json.gz"), "rt") as source:
        verify(Paths(), json.load(source))
