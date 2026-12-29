"""Projection and occurrence tests with four rows of side degree two."""
from collections import Counter
from functools import lru_cache
import gzip
from itertools import permutations, product
import json
from pathlib import Path

from model import Form, System, total
from verify import verify
from verify_five_low import equations
from verify_forest import forest

ZERO = Form()
D = range(4)



def row(i):
    return 3*i+1


def col(j):
    return 3*(5+j)+1


def actions(code):
    """Permute isolated edges, keeping the possible two-edge path separate."""
    size = list(map(int,code))
    for order in permutations(range(len(size))):
        if any(size[i] != size[j] for i,j in enumerate(order)):
            continue
        for reverse in product((False,True), repeat=len(code)):
            rows, cols = [], []
            for p, flip in zip(order, reverse):
                step = -1 if flip else 1
                a = sum(size[:p])
                rows.extend(range(a,a+size[p])[::step])
                cols.extend(range(a+p,a+p+size[p]+1)[::step])
            vertices = rows + [4] + [5+j for j in cols]
            yield [0] + [row(i)+a for i in vertices for a in range(3)]


def masks(code):
    path = "2" in code
    n = 4+len(code)
    from itertools import combinations_with_replacement
    for q in combinations_with_replacement((0,1,3), code.count("1")):
        v = 0
        for bit in q:
            v = 4*v + bit
        for mask in ([8*v+j for j in (0,1,2,3,5,7)] if path else [v]):
            if mask.bit_count() + 10-n >= 3:
                yield mask


class Four(System):
    def __init__(self,code):
        super().__init__()
        self.code = code
        self.support = [sum(1<<j for j in edge) for edge in forest(code)]
        self.U = range(4+len(code))
        self.actions = list(actions(code))
        self.order = len(self.actions)
        self.fixed = ([0] + [col(j)+a for j in self.U for a in (0,1)]
                      + [row(i)+a for i in D for a in (1,2)])
        self.g = {mask:self.local(mask) for mask in sorted(self.masks())}

        # Average f_w, P_w and T_w against invariant sums of anchors.
        if code == "211":
            groups = [(row(0),row(1)), (row(2),row(3)), (col(0),col(2)),
                      (col(1),), tuple(map(col,range(3,7)))]
        else:
            groups = [tuple(map(row,D)),tuple(map(col,self.U))]
        anchors = [[0]] + [[v+a for v in g] for g in groups for a in (0,1,2)]
        for label in anchors:
            for a in (0,1,2):
                self.eq.append(total(6*g[row(4)+a][v] +
                                     total(g[row(i)+a][v] for i in D) - g[0][v]
                                     for v in label for g in self.g.values()))
        self.eq.append(total(g[0][0] for g in self.g.values()) - 9*self.one)
        self.h = [self.project(mask,g) for mask,g in self.g.items()]
        # Scale the local forms by |Gamma| too. From here on all
        # expressions are sums over Gamma rather than averages.
        g = self.order
        self.eq = [g*f for f in self.eq]
        self.pos = [g*f for f in self.pos]
        self.blocks = [[ [g*f for f in row] for row in block] for block in self.blocks]
        self.combine()
        self.occurrence()

    def masks(self):
        return masks(self.code)

    def local(self, mask):
        # Use the z vector as in the one-extra-neighbour test, replacing
        # its mass bounds because the number of neighbours now varies.
        names, eqs, bounds, _ = equations(self.code,mask,1)
        def entry(tag):
            return self.var("g",mask,tag) if tag is not None else ZERO

        g = [[entry(tag) for tag in line] for line in names]
        self.blocks.append(g)
        self.eq.extend(total(v*entry(k) for k,v in eq.items()) for eq in eqs)
        self.pos.extend(total(-v*entry(k) for k,v in bound.items()) for bound in bounds[:6+len(self.U)])
        state, z = entry("state"), entry("zm")
        mass = total(g[0][col(j)] for j in self.U)
        self.pos.extend([(10-len(self.U))*state-9*z, 9*z-max(0,2-mask.bit_count())*state, state-z-mass])
        self.pos.append((7+len(self.U))*mass - (len(self.U)-1)*state -
                        8*total(g[col(j)+1][col(k)+2] for j in self.U for k in self.U if j != k))
        return g

    def visible(self, mask, u):
        if not u:
            return True
        i, a = divmod(u-1, 3)
        if i in D:
            return a == 1 or bool(mask & self.support[i])
        return bool(mask >> (i-5) & 1) == (a == 0)

    def project(self, mask, g, key=None):
        keep = [u for u in self.fixed if self.visible(mask,u)]
        def h(u,v):
            if u > v:
                return h(v,u)
            if u not in keep or v not in keep:
                return ZERO
            return self.var("h",mask if key is None else key,u,v) if u else g[row(4)][v]
        self.blocks.append([[h(u,v) for v in keep] for u in keep])
        self.pos.append(g[0][0] - 9*total(h(col(j),col(j)) for j in self.U))
        self.pos.append(g[0][0] - 36*total(h(col(j)+1,col(j)+1) for j in self.U))
        for a in (1,2):
            self.pos.append(g[0][0] - 36*total(h(row(i)+a,row(i)+a) for i in D))
        return h

    def combine(self):
        def orbit(u,v):
            return min(tuple(sorted((p[u],p[v]))) for p in self.actions)

        @lru_cache(None)
        def base(u,v):
            mult = Counter((p[u],p[v]) for p in self.actions)
            return total(c*g[a][b] for (a,b),c in mult.items() for g in self.g.values())

        def projected(i,u,v):
            if v < u:
                return projected(i,v,u)
            if not u:
                return base(row(i),v)
            if not self.visible(self.support[i],u) or not self.visible(self.support[i],v):
                return ZERO
            key = min((p[row(i)],*sorted((p[u],p[v]))) for p in self.actions)
            return self.order*self.var("d",key)

        for i in D:
            if min(p[row(i)] for p in self.actions) != row(i):
                continue
            keep = [u for u in self.fixed if self.visible(self.support[i],u)]
            self.blocks.append([[projected(i,u,v) for u in keep] for v in keep])

        @lru_cache(None)
        def whole(u,v):
            mult = Counter((p[u],p[v]) for p in self.actions)
            return (6*total(c*h(a,b) for (a,b),c in mult.items() for h in self.h)
                    + total(projected(i,u,v) for i in D))

        cols = list(map(col,self.U))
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


    def occurrence(self):
        """At least one outside row contains one of the four pairs."""
        weights = [(5 if any(mask & c == c for c in self.support) else -1, g)
                   for mask,g in self.g.items()]
        self.weighted(weights)

    def weighted(self, weights):
        @lru_cache(None)
        def entry(u,v):
            mult = Counter((p[u],p[v]) for p in self.actions)
            return total(c*q*g[a][b] for (a,b),c in mult.items() for q,g in weights)

        def restrict(lists, state=False):
            # Keep each list of labels and its two projections.
            rows = [[(i+a,w) for i,w in group] for group in lists for a in range(3)]
            if state:
                rows.insert(0,[(0,1)])
            def pair(x,y):
                return total(c*d*entry(i,j) for i,c in x for j,d in y)
            self.blocks.append([[pair(x,y) for x in rows] for y in rows])

        def plus(*labels):
            return [(v,1) for v in labels]

        def minus(i,j):
            return [(i,1),(j,-1)]

        i,j = (2,3) if self.code == "211" else (0,0)
        fixed = [plus(row(0),row(1)),plus(col(0),col(2)),plus(col(1))] if i else []
        fixed.extend([plus(*map(row,range(i,4))),plus(*map(col,range(j,len(self.U))))])
        restrict(fixed,True)
        if i:
            restrict([minus(row(0),row(1)),minus(col(0),col(2))])
        restrict([minus(row(i),row(i+1)),
                  minus(col(j),col(j+2)) + minus(col(j+1),col(j+3))])
        restrict([minus(col(j),col(j+1))])


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name("four_antichain.json.gz"), "rt") as source:
        table = json.load(source)
    for code in ("211","1111"):
        verify(Four(code), table[code])
