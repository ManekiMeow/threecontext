"""Match disjoint groups of low rows across the two orientations."""
from collections import Counter
from functools import lru_cache
import gzip
from itertools import permutations, product
import json
from pathlib import Path

from model import Form, System, total
from verify import residual
from verify_five_low import equations
from verify_forest import forest

ZERO = Form()


def row(i):
    return 3*i+1


def col(j):
    return row(4+j)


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
            vertices = rows + [len(rows)] + [len(rows)+1+j for j in cols]
            yield [0] + [row(i)+a for i in vertices for a in range(3)]


def masks(code):
    if code=="12":
        yield from (0,1,4,5,8,9,16,17,20,21)
    if code=="2":
        yield from (0,1,2,5)
    for mask in range(1<<(3+len(code))):
        if code=="21" and mask in (0,1,2,5,8,9,10,13):
            yield mask
        if code=="111" and mask in (0,1,3,5,7,15,21,23,31,63):
            yield mask


class Side(System):
    def column(self,j):
        return row(self.m+1+j)

    def __init__(self,code,other=3):
        super().__init__()
        self.code = code
        self.other = other
        self.m = m = len(forest(code))
        self.D = D = range(m)
        col = self.column
        self.support = [sum(1<<j for j in edge) for edge in forest(code)]
        self.U = range(m+len(code))
        self.actions = [p for p in actions(code) if code!="12" or p[row(2)]==row(2)]
        self.order = len(self.actions)
        self.y = len(self.actions[0])+1
        self.fixed = ([0] + [col(j)+a for j in self.U for a in (0,1)]
                      + [row(i)+a for i in D for a in (1,2)])
        self.g = {(mask,h):self.local((mask,h)) for mask in masks(code) for h in (0,1)}

        # Average f_w, P_w and T_w against invariant sums of anchors.
        if code=="12":
            groups = [(row(i),) for i in D]+[(col(0),col(1)),(col(2),),(col(3),),(col(4),)]
        elif code=="2":
            groups = [(row(0),row(1)),(col(0),col(2)),(col(1),)]
        elif code == "21":
            groups = [(row(0),row(1)), (row(2),), (col(0),col(2)),
                      (col(1),), tuple(map(col,range(3,5)))]
        else:
            groups = [tuple(map(row,D)),tuple(map(col,self.U))]
        anchors = [[0]] + [[v+a for v in g] for g in groups for a in (0,1,2)]
        for label in anchors+[[self.y+a] for a in range(3)]:
            for a in (0,1,2):
                self.eq.append(total((10-m)*g[row(m)+a][v] +
                                     total(g[row(i)+a][v] for i in D) - g[0][v]
                                     for v in label for g in self.g.values()))
                self.eq.append(total((10-m)*h*g[row(m)+a][v]-g[self.y+a][v]
                                     for v in label for (_,h),g in self.g.items()))
        self.eq.append(total(g[0][0] for g in self.g.values()) - 9*self.one)
        self.h = [self.project(mask,g,key=(mask,h)) for (mask,h),g in self.g.items()]
        # Scale the local forms by |Gamma| too. From here on all
        # expressions are sums over Gamma rather than averages.
        g = self.order
        self.eq = [g*f for f in self.eq]
        self.pos = [g*f for f in self.pos]
        self.blocks = [[ [g*f for f in row] for row in block] for block in self.blocks]
        self.combine()
        self.counts()

    def local(self, key):
        m,D,col = self.m,self.D,self.column
        mask,h = key
        # Use the z vector as in the one-extra-neighbour test, replacing
        # its mass bounds because the number of neighbours now varies.
        names, eqs, bounds, _ = equations(self.code,mask,1)
        def entry(tag):
            return self.var("g",key,tag) if tag is not None else ZERO

        g = [[entry(tag) for tag in line] for line in names]
        self.blocks.append(g)
        # Append the sum on the other low group Y and its projections.
        z,y = len(g)-1,len(g)
        for i in range(y,y+3):
            values = [entry(("Y",i-y,j)) for j in range(i+1)]
            for j in range(i):
                g[j].append(values[j])
            g.append(values)
        for a in range(3):
            self.eq.append(g[0][y+a]-g[y][y])
        for i in range(m+1+len(self.U)):
            j = row(i)
            if i<=m:
                self.eq.append(g[y][j]-(g[j][j] if i==m and h else ZERO))
            else:
                self.eq.extend([g[y][j]-g[y][j+2],g[y][j]-g[y+2][j]])
            self.eq.extend([g[y][j+1]-g[y+1][j+1],g[y+1][j]-g[y+1][j+1]])
            if i<=m:
                self.eq.extend([g[y][j+2]-g[y+2][j+2],g[y+2][j]-g[y+2][j+2]])
        self.eq.extend([g[y][z]-g[y+2][z],g[y+1][y]-g[y+1][y+1],g[y+2][y]-g[y+2][y+2]])

        def Y(a):
            return [(y+a,1)]

        def Z(a):
            return [(0,1),(y+a,-1)]+[(row(i)+a,-1) for i in D]

        for group,size,bit in ((Y,self.other,1),(Z,10-m-self.other,0)):
            for skip in range(2 if h==bit else 1):
                def labels(a):
                    return group(a)+([(row(m)+a,-1)] if skip else [])
                t = total(v*g[0][i] for i,v in labels(0))
                mixed = total(v*w*g[i][j] for i,v in labels(1) for j,w in labels(2))
                self.pos.append((size-1-skip)*t-8*mixed)
        self.eq.extend(total(v*entry(k) for k,v in eq.items()) for eq in eqs)
        self.pos.extend(total(-v*entry(k) for k,v in bound.items()) for bound in bounds[:m+2+len(self.U)])
        state, z = entry("state"), entry("zm")
        mass = total(g[0][col(j)] for j in self.U)
        self.pos.extend([(10-len(self.U))*state-9*z, 9*z-max(0,m-1-mask.bit_count())*state, state-z-mass])
        self.pos.append((7+len(self.U))*mass - (len(self.U)-1)*state -
                        8*total(g[col(j)+1][col(k)+2] for j in self.U for k in self.U if j != k))
        return g

    def visible(self, mask, u):
        m,D = self.m,self.D
        if not u:
            return True
        i, a = divmod(u-1, 3)
        if i in D:
            return a == 1 or bool(mask & self.support[i])
        return bool(mask >> (i-m-1) & 1) == (a == 0)

    def project(self, mask, g, key=None):
        m,D,col = self.m,self.D,self.column
        keep = [u for u in self.fixed if self.visible(mask,u)]
        def h(u,v):
            if u > v:
                return h(v,u)
            if u not in keep or v not in keep:
                return ZERO
            return self.var("h",mask if key is None else key,u,v) if u else g[row(m)][v]
        self.blocks.append([[h(u,v) for v in keep] for u in keep])
        self.pos.append(g[0][0] - 9*total(h(col(j),col(j)) for j in self.U))
        self.pos.append(g[0][0] - 36*total(h(col(j)+1,col(j)+1) for j in self.U))
        for a in (1,2):
            self.pos.append(g[0][0] - 36*total(h(row(i)+a,row(i)+a) for i in D))
        return h

    def combine(self):
        m,D,col = self.m,self.D,self.column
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
            return ((10-m)*total(c*h(a,b) for (a,b),c in mult.items() for h in self.h)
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



    def counts(self):
        m,D,col = self.m,self.D,self.column
        scale = self.order
        sym = [p+list(range(self.y-1,self.y+3)) for p in self.actions]
        use = [u for u in range(self.y+3) if (u<row(m) or u>=col(0)) and u!=self.y-1]
        for a,b in product(use,repeat=2):
            if a>b:
                continue
            mult = Counter(tuple(sorted((p[a],p[b]))) for p in sym)
            if min(mult)!=(a,b):
                continue
            self.eq.append(total(scale*n*((10-m)*h-self.other)*g[i][j]
                                 for (i,j),n in mult.items() for (_,h),g in self.g.items()))
        for (_,h),g in self.g.items():
            if h:
                if self.code=="12":
                    self.eq.append(scale*(g[self.y+1][row(m)]-g[row(m)+1][row(m)+1]))
                t,p = g[0][row(m)],g[0][0]
                self.pos.append(scale*(14*p-135*t))
                for a,d in ((row(m)+1,2),(row(m)+2,7)):
                    for x in (7,8,9):
                        self.pos.append(scale*(900*d*g[a][a]-180*x*t+x*x*p))


class Joint(System):
    def __init__(self,X,Y):
        super().__init__()

        def add(code,id):
            p = Side(code,len(forest(X if id else Y)))
            m,D = p.m,p.D
            tr = {0:0}
            for k,v in p.ids.items():
                if v:
                    tr[v] = self.ids.setdefault((id,k),len(self.ids))

            def rename(a):
                return Form({tr[k]:v for k,v in a.items()})

            def r(a):
                return (48//p.order)*rename(a)

            self.eq.extend(r(a) for a in p.eq)
            self.pos.extend(r(a) for a in p.pos)
            self.blocks.extend([[r(v) for v in z] for z in b] for b in p.blocks)

            def moment(a,b,h=None):
                return total(rename(g[a][b]) for (_,j),g in p.g.items() if h is None or h==j)

            def vals(a,b):
                fixed = total(moment(row(i)+a,row(j)+b) for i in D for j in D)
                diag = total(moment(row(i)+a,row(i)+b) for i in D)
                opposite = (10-m)*moment(row(m)+a,row(m)+b,1)
                other = (10-m)*moment(row(m)+a,row(m)+b,0)
                cross = (10-m)*total(moment(row(i)+a,row(m)+b,1) for i in D)
                return fixed,diag,opposite,other,cross,moment(p.y+a,p.y+b)

            return {(a,b):vals(a,b) for a,b in product(range(3),repeat=2)}

        x = add(X,0)
        y = x if X==Y else add(Y,1)
        swap = (0,2,1)
        for a,b in product(range(3),repeat=2):
            u,v = swap[a],swap[b]
            self.eq.extend(48*t for t in (x[a,b][0]-y[u,v][5],y[a,b][0]-x[u,v][5]))
            self.eq.extend(48*t for t in (x[a,b][1]-y[u,v][2],x[a,b][2]-y[u,v][1],
                                         x[a,b][3]-y[u,v][3],x[a,b][4]-y[v,u][4]))
        low = x[0,0][1]+y[0,0][1]
        mix = x[1,2][0]+y[1,2][0]+x[1,2][4]+x[2,1][4]
        k = len(forest(X))+len(forest(Y))
        self.pos.extend((48*(low-(k-1)*self.one),48*((k+7)*low-(9*(k-1))*self.one-8*mix)))


class Shared(Side):
    """Pattern 12 on both sides, sharing only the last row."""
    def __init__(self):
        super().__init__("12",2)

        def moment(a,b,h=None):
            return total(g[a][b] for (_,j),g in self.g.items() if h is None or h==j)

        groups = [lambda a:[row(0)+a,row(1)+a],lambda a:[row(2)+a],lambda a:[self.y+a]]
        vals = {}
        for a,b in product(range(3),repeat=2):
            for i,j in product(range(3),repeat=2):
                vals[i,j,a,b] = total(moment(c,d) for c in groups[i](a) for d in groups[j](b))
            vals[0,a,b] = total(moment(c,d) for c,d in zip(groups[0](a),groups[0](b)))
            vals[1,a,b] = moment(row(2)+a,row(2)+b)
            vals[2,a,b] = 7*moment(row(3)+a,row(3)+b,1)
            vals[3,a,b] = 7*moment(row(3)+a,row(3)+b,0)

        swap,order = (0,2,1),(2,1,0,3)
        for a,b in product(range(3),repeat=2):
            u,v = swap[a],swap[b]
            for i,j in product(range(3),repeat=2):
                self.eq.append(self.order*(vals[i,j,a,b]-vals[order[i],order[j],u,v]))
            for i in range(4):
                self.eq.append(self.order*(vals[i,a,b]-vals[order[i],u,v]))
        self.pos.append(self.order*(total(vals[i,0,0] for i in range(3))-4*self.one))


def bound(s,cert):
    constant,res = residual(s,cert)
    cost = Counter()
    for key,i in s.ids.items():
        if key[0] in ("g","h"):
            cost[0,key[1]] += 9*abs(res.get(i,0))
        elif isinstance(key[0],int) and key[1][0] in ("g","h"):
            side,(_,group,*_) = key
            cost[side,group] += 9*abs(res.get(i,0))
        else:
            cost[None] += abs(res.get(i,0))
    return constant,cost[None]+sum(max((v for k,v in cost.items() if k and k[0]==j),default=0)
                                  for j in (0,1))


CASES = (("111","111"),("21","21"),("21","111"))

if __name__=="__main__":
    with gzip.open(Path(__file__).with_name("opposite_triples.json.gz"),"rt") as source:
        certs = json.load(source)
    with gzip.open(Path(__file__).with_name("opposite_five.json.gz"),"rt") as source:
        for k,v in json.load(source).items():
            if k in ("21-2","12-12"):
                certs[k] = v
    for x,y in CASES+(("21","2"),("12","12")):
        s = Shared() if x=="12" else Joint(x,y)
        C,E = bound(s,certs[x+"-"+y])
        if C+E>=0:
            raise ValueError((x,y,C,E))
        print(f"{x}/{y}: {len(s.ids)} variables, {len(s.blocks)} blocks, upper bound {C+E}")
