"""Audit the local identities against an indefinite Hermitian form."""
import random
from itertools import combinations, product
from functools import lru_cache

from verify_seven_leaf import Local


def check(full):
    # Edges of a triangle-free example. Each pair is connected.
    a = [0, *range(6, 15)]
    b = [3, 4, 5, *range(15, 22)]
    c = [1, 2, *range(22, 30)]
    rows = (a, b, c)
    edges = {(0, 1), (0, 2), (1, 3), (2, 4), (2, 5)}
    if full:
        edges.add((2, 3))
    def add(i, j):
        if i > j:
            i,j = j,i
        edges.add((i,j))
    def adjacent(i, j):
        return (min(i,j),max(i,j)) in edges
    for i in b[3:]:
        add(i, 0)
    for i, mask in enumerate([3,5,2,4,0,1,2,4]):
        for j in range(3):
            if mask>>j & 1:
                add(22+i, 3+j)
        for j in [i, i+1]:
            add(22+i, 15+j%7)
    for v, pat in zip(a[1:], [(1,4), (1,5), (1,2), (2,), (3,4), (5,), (3,), (4,), ()]):
        for j in pat:
            add(v,j)
        for l in [15+(v-6)%7, 15+(v-5)%7]:
            add(v,l)
        for w in c[2:]:
            if not any(adjacent(v,j) and adjacent(j,w)for j in b):
                add(v,w)
    assert not any(adjacent(i,j) and adjacent(i,k) and adjacent(j,k)for i,j,k in product(*rows))
    # Fix t_i and assign Gaussian integer perturbations with exact
    # row and column sums by elimination along a spanning tree.
    rand = random.Random(23)
    mass = {}
    for row in rows:
        t = [rand.randint(83, 96) for _ in row[:-1]]
        t.append(900-sum(t))
        mass.update({i:x/100 for i,x in zip(row,t)})
    inner={(i,i):mass[i]for i in mass}
    for left,right in combinations(rows,2):
        part = left+right
        q = part[:1]
        parent = {}
        for i in q:
            for j in part:
                if j not in q and adjacent(i,j):
                    parent[j] = i
                    q.append(j)
        assert len(q)==20
        def put(i,j,v):
            inner[i,j]=v
            inner[j,i]=v.conjugate()
        for i,j in product(left,right):
            if adjacent(i,j) and parent.get(i)!=j and parent.get(j)!=i:
                put(i,j,(rand.randrange(-4,5)+1j*rand.randrange(-3,4))/13)
        for i in q[:0:-1]:
            put(i,parent[i],mass[i]-sum(inner.get((i,j),0)for j in part if j!=i))
        for i in part:
            assert abs(sum(inner.get((i,j),0)for j in part)-2*mass[i])<1e-10
    def vec(name,swap,k):
        def label(i):
            return 9-i if swap and i in (4,5) else k if i==6 else i
        if not name:
            return [(i,1)for i in a]
        i=label(name[0])
        if len(name)==1:return [(i,1)]
        m=name[1]
        targets=rows[-m-1] if m<0 else [label(m)]
        return [(j,inner[j,i]/mass[j])for j in targets if (j,i)in inner]
    def dot(v,w):
        return sum(x.conjugate()*y*inner.get((i,j),0)for i,x in v for j,y in w).real
    def match(c,p,h,k):
        return p==tuple(sorted(9-i if h and i in (4,5)else i for i in range(6)if adjacent(k,i)))
    s=Local(full,False)
    xs=[0]*len(s.ids)
    xs[0]=1
    for name,i in s.ids.items():
        if not i:continue
        side,pat,v,w=name
        bank=[(h,k) for k in ([None] if side is None else rows[side][1 if side==0 else 3 if side==1 else 2:])for h in (False,True)
              if k is None or match(side,pat,h,k)]
        xs[i]=sum(dot(vec(v,h,k),vec(w,h,k)) if v or w else 1 for h,k in bank)/2
    err=max(abs(sum(xs[i]*x for i,x in row.items()))for row in s.eq)
    print(full,len(s.eq),err)
    assert err<1e-9

for full in (False,True):
    check(full)
