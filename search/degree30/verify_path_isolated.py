"""Three pairs forming a path and an isolated edge force witnesses."""
from collections import Counter
from functools import lru_cache
import gzip
from itertools import product
import json
from pathlib import Path

from model import Form, System, total
from verify import residual
from verify_disjoint_four import decompose, pair, f
from verify_forest import gram

ZERO = Form()
FIXED = range(4)
COLS = range(7)
VERTICES = range(12)
D, m, r = 3, 4, 6


def c(j):
    return f(m+1+j)


def move(mask,p):
    return sum(1<<p[j] for j in range(5) if mask>>j&1)


def actions(pivot):
    for p,q in (((0,1,2),(0,1,2)), ((1,0,2),(2,1,0))):
        for other in ((3,4),(4,3)):
            cols = q + other + (5,6)
            if move(pivot,cols)==pivot:
                vertices = p + (3,4) + tuple(5+j for j in cols)
                yield cols,vertices,[0]+[f(i)+k for i in vertices for k in range(3)]


def patterns(group_data):
    for mask in range(32):
        if mask&3==3 or mask&6==6:
            continue
        if all(move(mask,q)>=mask for q,_,_ in group_data):
            yield mask


class Pivot(System):
    def __init__(self,pivot):
        super().__init__()
        self.support = (3,6,24,pivot|32)
        group_data = list(actions(pivot))
        self.acts = [a for _,_,a in group_data]
        self.order = len(self.acts)
        self.stabilizers = {v:[a for q,_,a in group_data if move(v,q)==v]
                            for v in sorted(patterns(group_data))}
        self.g = {v:self.local(v) for v in self.stabilizers}
        groups = [sorted({p[i] for _,p,_ in group_data}) for i in VERTICES
                  if i!=m and min(p[i] for _,p,_ in group_data)==i]
        anchors = [[0]]+[[f(i)+a for i in q] for q in groups for a in range(3)]
        for label in anchors:
            for a in range(3):
                self.eq.append(total(r*g[f(m)+a][v]+total(g[f(i)+a][v] for i in FIXED)-g[0][v]
                                     for v in label for g in self.g.values()))
        self.eq.append(total(g[0][0] for g in self.g.values()) - 9*self.one)
        self.labels = [0]+[c(j)+a for j in COLS for a in (0,1)]
        self.labels += [f(i)+a for i in FIXED for a in (1,2)]
        self.h = [self.project(mask,g) for mask,g in self.g.items()]
        # Scale the local forms by |Gamma| too. From here on all
        # expressions are sums over Gamma rather than averages.
        a = self.order
        self.eq = [a*q for q in self.eq]
        self.pos = [a*q for q in self.pos]
        self.blocks = [[[a*q for q in row] for row in b] for b in self.blocks]
        self.combine()

    def local(self,mask):
        # Hidden buckets 5,6,7,8 = w only, neither, both, v only.
        # The dummy row forces all buckets to exist. Delete it immediately.
        supports = self.support[:3]+(self.support[3]|128,mask|128|256,256)
        edges = [tuple(j for j in range(9) if x>>j&1) for x in supports]
        raw = gram(edges)
        keep = list(range(f(m+1))) + list(range(f(m+2),len(raw)))
        names = [[raw[i][j] for j in keep] for i in keep]
        for j in range(5,9):
            names[c(j)+1][c(j)+2]=names[c(j)+2][c(j)+1]=('hidden',j)
        stab = [a+list(range(c(7),c(9)))for a in self.stabilizers[mask]]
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
                self.eq.append(total(line[c(j)+a] for j in range(9))-line[0])
        for i,j in product(range(m+1),repeat=2):
            if i!=j and supports[i]&supports[j]==supports[j]:self.eq.append(g[f(i)+1][f(j)+2])
        self.pos.extend(g[0][0]-9*g[0][f(i)] for i in range(m+6))
        self.pos.append(5*g[0][0]-9*total(g[0][c(i)] for i in range(5,9)))
        for i in (3,4):
            k=(supports[i]&31).bit_count()
            t=total(g[0][c(j)] for j in edges[i] if j>=5)
            self.pos.extend([9*t-max(0,2-k)*g[0][0],min(5,7-k)*g[0][0]-9*t])
        mixed = total(g[c(q)+1][c(l)+2] for q,l in product(range(5,9),repeat=2))
        self.pos.append(4*total(g[0][c(j)] for j in range(5,9))-8*mixed)
        self.pos.extend(14*g[0][0]-135*g[0][f(i)] for i in range(D))
        cross = total(g[f(i)+1][f(j)+2] for i in range(m+1) for j in range(m+1) if i!=j)
        self.pos.append((m+8)*total(g[0][f(i)] for i in range(m+1))-m*g[0][0]-8*cross)
        # Recombine (5,7) and (6,8) so only membership at w matters.
        tab=[[i] if i<c(5) else [i,i+6] for i in range(c(7))]
        return [[total(g[i][j]for i in a for j in b)for b in tab]for a in tab]

    def visible(self,mask,u,marked=False):
        if not u:
            return True
        i,a = divmod(u-1,3)
        if i in FIXED:
            return (i==3 and marked) or a==1 or bool(mask & self.support[i])
        return (i>=m+6 and marked) or bool(mask>>(i-m-1)&1)==(a==0)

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
        keep = [u for u in self.labels if self.visible(mask,u,True)]
        stab = self.stabilizers[mask]
        def h(u,v):
            if u>v:
                return h(v,u)
            if u not in keep or v not in keep:
                return ZERO
            if not u:
                return g[f(m)][v]
            key = min(pair(p[u],p[v]) for p in stab)
            return self.var("h",mask,key)
        self.test(keep,h)
        for a,limit in [(0,9),(1,36)]:
            self.pos.append(g[0][0]-limit*total(h(c(j)+a,c(j)+a) for j in range(5)))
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
            return (r*total(k*h(a,b) for (a,b),k in mult.items() for h in self.h)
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
        rest = [a for a in self.labels if a and a not in cols and a!=c(6)+1]
        self.blocks.append([[base(u,v)-whole(u,v) for u in rest] for v in rest])


def bound(system,cert):
    constant,res = residual(system,cert)
    cost = Counter()
    for key,i in system.ids.items():
        group = key[1] if key[0] in ("g","h") else None
        cost[group] += 9*abs(res.get(i,0))
    error = cost.pop(None,0)+max(cost.values())
    return constant,error


CASES = (24,25,26,29)


if __name__=="__main__":
    with gzip.open(Path(__file__).with_name("path_isolated.json.gz"),"rt") as source:
        certs = json.load(source)
    for k in CASES:
        s = Pivot(k)
        C,E = bound(s,certs[str(k)])
        if C+E>=0:
            raise ValueError((k,C,E))
        print(f"{k}: {len(s.g)} masks, {len(s.blocks)} blocks, upper bound {C+E}",flush=True)
