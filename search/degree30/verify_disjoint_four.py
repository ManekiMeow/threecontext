"""One fixed outside row and one marked outside row for four disjoint pairs."""
from collections import Counter
from functools import lru_cache
import gzip
from itertools import permutations, product
import json
from pathlib import Path

from model import Form, System, total
from verify import residual
from verify_forest import gram

ZERO = Form()
FIXED = range(5)
COLS = range(10)
VERTICES = range(16)
SUPPORT = (3,12,48,192)


def f(i):
    return 3*i+1


def c(j):
    return f(6+j)


def pair(u,v):
    return (u,v) if u<=v else (v,u)


def move(mask,p):
    return sum(1<<p[j] for j in COLS if mask>>j&1)


def group(pivot):
    for sigma in permutations(range(4)):
        for flips in product((False,True),repeat=4):
            q = tuple(2*sigma[i]+(a^flips[i]) for i in range(4) for a in range(2))
            for last in ((8,9),(9,8)):
                cols = q+last
                if move(pivot,cols)==pivot:
                    vertices = sigma + (4,5) + tuple(6+j for j in cols)
                    yield cols,vertices,[0]+[f(i)+k for i in vertices for k in range(3)]


def patterns(pivot,omitted,actions):
    for x in product((0,1,2),repeat=4):
        for y in range(4):
            mask = sum(a<<2*i for i,a in enumerate(x)) + 256*y
            if mask == pivot or mask.bit_count()<3:
                continue
            if ((mask&255).bit_count(),y.bit_count()) in omitted:
                continue
            if all(move(mask,q)>=mask for q,_,_ in actions):
                yield mask


def decompose(g,stabilizer):
    """Use orbit sums and within-orbit differences as separate tests."""
    if len(stabilizer)==1:
        yield [a[:-3] for a in g[:-3]]
        return
    parts = {min(p[i] for p in stabilizer) for i in range(len(g))}
    groups = [sorted({p[i] for p in stabilizer}) for i in sorted(parts)]
    sums = [[(j,1) for j in q] for q in groups if max(q)<len(g)-3]
    differences = [[(j,1),(q[0],-1)] for q in groups for j in q[1:]]
    for lists in (sums,differences):
        a = [[total(x*y*g[i][j] for i,x in u for j,y in v) for v in lists] for u in lists]
        # Keep each connected part of the nonzero pattern separately.
        done = set()
        for start in range(len(a)):
            if start in done:
                continue
            pending = [start]
            done.add(start)
            comp = []
            while pending:
                i = pending.pop()
                comp.append(i)
                for j,q in enumerate(a[i]):
                    if j not in done and any(q.values()):
                        pending.append(j)
                        done.add(j)
            yield [[a[i][j] for j in comp] for i in comp]


class Pivot(System):
    def __init__(self,pivot,omitted=(),simple=False):
        super().__init__()
        self.support = SUPPORT+(pivot,)
        group_data = list(group(pivot))
        self.acts = [a for _,_,a in group_data]
        self.order = len(self.acts)
        self.stabilizers = {v:[a for q,_,a in group_data if move(v,q)==v]
                            for v in sorted(patterns(pivot,omitted,group_data))}
        self.g = {v:self.local(v) for v in self.stabilizers}
        groups = [sorted({p[i] for _,p,_ in group_data}) for i in VERTICES
                  if i!=5 and min(p[i] for _,p,_ in group_data)==i]
        anchors = [[0]]+[[f(i)+a for i in q] for q in groups for a in range(3)]
        for label in anchors:
            for a in range(3):
                self.eq.append(total(5*g[f(5)+a][v]+total(g[f(i)+a][v] for i in FIXED)-g[0][v]
                                     for v in label for g in self.g.values()))
        self.eq.append(total(g[0][0] for g in self.g.values()) - 9*self.one)
        self.labels = [0]+[c(j)+a for j in COLS for a in (0,1)]
        self.labels += [f(i)+a for i in FIXED for a in (1,2)]
        if not simple:
            self.h = [self.project(mask,g) for mask,g in self.g.items()]
        # Scale the local forms by |Gamma| too. From here on all
        # expressions are sums over Gamma rather than averages.
        a = self.order
        self.eq = [a*q for q in self.eq]
        self.pos = [a*q for q in self.pos]
        self.blocks = [[[a*q for q in row] for row in b] for b in self.blocks]
        if not simple:
            self.combine()

    def local(self,mask):
        # The dummy row forces all ten columns to be present in gram.
        # Delete that row and its projections immediately.
        supports = self.support+(mask,512)
        edges = [tuple(j for j in COLS if x>>j&1) for x in supports]
        raw = gram(edges)
        keep = list(range(f(6))) + list(range(f(7),len(raw)))
        names = [[raw[i][j] for j in keep] for i in keep]
        stab = self.stabilizers[mask]
        def entry(i,j):
            if names[i][j] is None:
                return ZERO
            key = min(names[p[i]][p[j]] for p in stab)
            return self.var("g",mask,key)
        g = [[entry(i,j) for j in range(len(names))] for i in range(len(names))]
        self.blocks.extend(decompose(g,stab))
        for i,sup in enumerate(edges[:-1]):
            self.eq.append(g[0][f(i)]-total(g[f(i)][c(j)] for j in sup))
        for line in g:
            for a in range(3):
                self.eq.append(total(line[c(j)+a] for j in COLS)-line[0])
        self.pos.extend(g[0][0]-9*g[0][f(i)] for i in VERTICES)
        self.pos.extend(14*g[0][0]-135*g[0][f(i)] for i in range(4))
        cross = total(g[f(i)+1][f(j)+2] for i in range(6) for j in range(6) if i!=j)
        self.pos.append(13*total(g[0][f(i)] for i in range(6))-5*g[0][0]-8*cross)
        return g

    def visible(self,mask,u):
        if not u:
            return True
        i,a = divmod(u-1,3)
        if i in FIXED:
            return a==1 or bool(mask & self.support[i])
        return bool(mask>>(i-6)&1)==(a==0)

    def test(self,use,h):
        skip = []
        for a in (1,2):
            present = [u for u in use if u>=c(0) and u%3==a]
            skip.append(present[-1])
            for v in use:
                self.eq.append(total(h(u,v) for u in present)-h(0,v))
        keep = [u for u in use if u not in skip]
        self.blocks.append([[h(a,b) for b in keep] for a in keep])

    def project(self,mask,g):
        keep = [u for u in self.labels if self.visible(mask,u)]
        stab = self.stabilizers[mask]
        def h(u,v):
            if u>v:
                return h(v,u)
            if u not in keep or v not in keep:
                return ZERO
            if not u:
                return g[f(5)][v]
            key = min(pair(p[u],p[v]) for p in stab)
            return self.var("h",mask,key)
        self.test(keep,h)
        for a,limit in [(0,9),(1,36)]:
            self.pos.append(g[0][0]-limit*total(h(c(j)+a,c(j)+a) for j in COLS))
        for a in (1,2):
            self.pos.append(g[0][0]-36*total(h(f(i)+a,f(i)+a) for i in FIXED))
        return h

    def combine(self):
        def orbit(u,v):
            return min(pair(p[u],p[v]) for p in self.acts)

        @lru_cache(None)
        def base(u,v):
            mult = Counter(pair(p[u],p[v]) for p in self.acts)
            return total(k*g[a][b] for (a,b),k in mult.items() for g in self.g.values())

        def projected(i,u,v):
            if v<u:
                return projected(i,v,u)
            if not u:
                return base(f(i),v)
            if not self.visible(self.support[i],u) or not self.visible(self.support[i],v):
                return ZERO
            key = min((p[f(i)],*pair(p[u],p[v])) for p in self.acts)
            return self.order*self.var("d",key)

        for i in FIXED:
            if min(p[f(i)] for p in self.acts)==f(i):
                use = [u for u in self.labels if self.visible(self.support[i],u)]
                self.test(use,lambda u,v:projected(i,u,v))

        @lru_cache(None)
        def whole(u,v):
            mult = Counter(pair(p[u],p[v]) for p in self.acts)
            return (5*total(k*h(a,b) for (a,b),k in mult.items() for h in self.h)
                    + total(projected(i,u,v) for i in FIXED))
        cols = list(map(c,COLS))
        for a in self.labels:
            for b in self.labels:
                if a>b or orbit(a,b)!=(a,b):
                    continue
                if a in cols:
                    self.eq.append(whole(a,b)-base(a+2,b))
                elif b in cols:
                    self.eq.append(whole(a,b)-base(a,b+2))
        rest = [a for a in self.labels if a and a not in cols and a!=c(9)+1]
        self.blocks.append([[base(u,v)-whole(u,v) for u in rest] for v in rest])


def bound(system,cert):
    constant,res = residual(system,cert)
    cost = Counter()
    for key,i in system.ids.items():
        group = key[1] if key[0] in ("g","h") else None
        cost[group] += (9 if key[-1]=="state" else 1)*abs(res.get(i,0))
    error = cost.pop(None,0)+max(cost.values())
    return constant,error

# Each row gives the chosen pivot and the earlier exclusions used for
# the other five rows. Omitting fewer than all prior types only weakens
# the test, as in the third test below.
CASES = (
    (769,()),
    (85,(769,)),
    (773,(769,)),
    (853,(769,85,773)),
    (341,(769,85,773,853)),
    (789,(769,85,773,853,341)),
    (21,(769,85,773,853,341,789)),
    (261,(769,85,773,853,341,789,21)),
    (277,(769,85,773,853,341,789,21,261)),
)


def kind(mask):
    return (mask&255).bit_count(),(mask>>8).bit_count()


def cases():
    done = set()
    for pivot,earlier in CASES:
        if not set(earlier)<=done:
            raise ValueError("unproved omission")
        done.add(pivot)
        yield pivot,tuple(map(kind,earlier))
    if {kind(mask) for mask in done}!={(k,h) for k in range(1,5) for h in range(3) if k+h>=3}:
        raise ValueError("type coverage")


if __name__=="__main__":
    with gzip.open(Path(__file__).with_name("disjoint_four.json.gz"),"rt") as source:
        certs = json.load(source)
    for pivot,omitted in cases():
        system = Pivot(pivot,omitted)
        C,E = bound(system,certs[str(pivot)])
        if C+E>=0:
            raise ValueError((pivot,C,E))
        print(f"{kind(pivot)}: {len(system.g)} patterns, {len(system.blocks)} blocks, upper bound {C+E}")
