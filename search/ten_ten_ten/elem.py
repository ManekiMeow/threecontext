"""The averaged model for three contexts of ten events, on every pair type that the graph facts allow (exclusions/14-ten-ten-ten.md, sections 3 and 4).
Every statement here and in model/ that adds a row is proved in exclusions/14-ten-ten-ten/, quoted by the line number of the program: do not insert or remove lines.
usage: elem.py caps (exact proof of the table of degree caps)   |   elem.py OUT DIM19 [key=value]   keys: sum=, deg=, leaf=0/1 (restrict the degree classes), case=leaf   writes OUT.npz, OUT.pkl"""
import sys,os,time,pickle; from fractions import Fraction as F; from collections import defaultdict
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[HERE,os.path.join(HERE,'model')]; sys.setrecursionlimit(10000); __debug__ or sys.exit('run without -O: the checks are assert statements')   # model/: modules of the branch research/ghz-pair-reflection (7f81bfb), unchanged
import d19
def cap(d,enhanced=False):
    """10 p <= num/den: maximum of 1/(1/x+1/y+1/z), x+y+z=1, (a-1)/9<=x<=a/9, (b-1)/9<=y<=b/9 (concave), and 2/5 for a leaf"""
    a,b=sorted(d); T={(2,2):(25,27),(2,3):(40,39),(2,4):(28,27),(2,5):(40,39),(3,5):(200,189),(4,5):(40,39),(2,6):(25,27),(3,6):(25,27),(2,7):(20,27),(3,7):(2,3),(2,8):(14,27),(4,6):(50,69),(5,5):(20,27)}
    if a==1: return (80,297) if b==9 else (2,5)
    return T.get((a,b),(10,9))
def check_caps():
    """exact proof of the table: for l+m+n=1 the bound p <= l^2 x + m^2 y + n^2 (1-x-y) is linear in x and y, so its maximum over (a-1)/9 <= x <= a/9, (b-1)/9 <= y <= b/9, x+y <= 1 is at a corner
    (exclusions/14-ten-ten-ten/facts.md, section 6). A single neighbour (a = 1, b < 9) has 2/5 from section 8 there; the degrees (1,1) do not occur."""
    W={(1,9):(16,1,16),(2,2):(5,5,2),(2,3):(6,4,3),(2,4):(7,4,4),(2,5):(6,3,4),(2,6):(5,2,5),(2,7):(4,1,4),(2,8):(7,1,7),(3,5):(8,5,8),(3,6):(5,2,5),(3,7):(3,1,6),(4,5):(4,3,6),(4,6):(5,3,15),(5,5):(1,1,4)}
    for a,b in [(a,b) for a in range(1,10) for b in range(a,11-a)]:
        if a==1 and b<9: assert (a,b)==(1,1) or cap((a,b))==(2,5); continue
        l,m,n=W.get((a,b),(1,1,1)); s=l+m+n; corners=[(x,y) for x in (a-1,a) for y in (b-1,b) if x+y<=9]
        best=max(F(10*(l*l*x+m*m*y+n*n*(9-x-y)),9*s*s) for x,y in corners)
        assert best==F(*cap((a,b)))==F(*cap((b,a)))
        print((a,b),'weights',(l,m,n),'10 p <=',best)
    print('all caps proved')
d19.cap=cap
import refine,model,whole,twice,variance19,coupled,marginals,swapped,swapped_twice,pathcov,wedges,fastcancel,curvature,adjacent_mass,rootwords,edge_commutator,incidence,incidence_projection,pair_charge,fan,inspect
from model import Form,total; from projections import Projected; from math import comb
assert coupled.cap is cap and pathcov.cap is cap and variance19.cap is cap
refine.install('full','full','full')
src=inspect.getsource(swapped); assert src.count('range(1, 8)')==1; exec(compile(src.replace('range(1, 8)','range(1, 11)'),'swapped.py','exec'),swapped.__dict__)
def where():
    f=sys._getframe(2); out=[]
    while f:
        n=os.path.basename(f.f_code.co_filename); out.append(f'{n}:{f.f_code.co_name}:{f.f_lineno}')
        if len(out)>=5 or f.f_code.co_name=='problem': break
        f=f.f_back
    return tuple(out)
class T(list):
    def __init__(s,it=(),tags=None): super().__init__(it); s.tags=list(tags) if tags is not None else [('?',)]*len(s)
    def append(s,x): super().append(x); s.tags.append(where())
    def extend(s,it): it=list(it); w=where(); super().extend(it); s.tags.extend([w]*len(it))
    def __delitem__(s,i): super().__delitem__(i); del s.tags[i]
    def __iadd__(s,it): s.extend(it); return s
    def pop(s,i=-1): s.tags.pop(i); return super().pop(i)
    def insert(s,i,x): super().insert(i,x); s.tags.insert(i,where())
    def __setitem__(s,i,v):
        if isinstance(i,slice): w=where(); v=list(v); s.tags[i]=[w]*len(v)
        super().__setitem__(i,v)
def seta(self,k,v):
    if k in('eq','pos','blocks') and not isinstance(v,T):
        cur=self.__dict__.get(k); m={id(r):t for r,t in zip(cur,cur.tags)} if cur is not None else {}; v=T(v,[m.get(id(r),('?',)) for r in v])
    object.__setattr__(self,k,v)
model.System.__setattr__=seta
class Elem(whole.Whole):
    def mass(self,x,r): self.pos.extend([x,10*r-9*x])
    def possible(self,c,edge,n,d,e):
        if c[1]==0:
            if min(d)==min(e)==1: return False
            for b,z in ((n[1],n[2]),(n[2],n[1])):
                if bool(b[0])!=bool(z[1]) or bool(b[1])!=bool(z[0]): return False
                if sum(b)<2 or z[2]>10-sum(b): return False
        elif edge:
            if d[0]==e[0]==1: return False
            for u,v in ((d,e),(e,d)):
                if u[0]==1 and v[1]!=10-u[1]: return False
        else:
            m=n[2][2]
            if not m or m>10-max(d[0],e[0]): return False
        return True
    def profile(self,c,edges,n):
        if (c,edges,n) in self.pairs: return Projected.profile(self,c,edges,n)
        d,e=[tuple(k[i]+k[2]+int(bool(edges) and c[1-i]==a) for a,k in enumerate(n) if c[i]!=a) for i in (0,1)]
        if d not in self.D or e not in self.D or not self.possible(c,edges,n,d,e): return Form(),[[Form()]*3]*3,[]
        r,g,l=Projected.profile(self,c,edges,n)
        if not r: return r,g,l
        if not c[1]:
            if any(min(k[0],k[1])==0 for k in n[1:]): self.pos.append(16*r-9*g[1][1]-9*g[2][2])
            for a,b in ((1,2),(2,1)):
                m=n[a][2]; u=10-sum(n[b])
                if not m or u>=8: continue
                need=max(0,m-sum(comb(u,k) for k in range(3,u+1)))
                if need:
                    j=3+l.index((a,3)); deficit=10*m*r-9*g[j][j]; self.pos.append(15*deficit-10*need*r if u!=1 else 25*deficit-160*r)
        if edges and c[1]:                      # x a leaf with the single neighbour y: c_x <= phi(c_y), phi concave (3.83b); tangents at c_y = 1/9 and 4/45
            for u,x,y in ((d,1,2),(e,2,1)):
                if u[0]==1: self.pos.extend([10*r-4*g[x][x]-9*g[y][y],128*r-125*g[x][x]-99*g[y][y]])
        for i,typ in enumerate((d,e),1):
            a,b=cap(typ)
            if (a,b)!=(10,9): self.pos.append(a*r-b*g[i][i])
        return r,g,l
    def build(self,D):
        self.D=set(D); Projected.build(self,D,0)
        for d in D:
            rows=list(self.rows(0,d))
            if rows: self.pos.append(10*total(p.r for p in rows)-9*total(p.g[1][1] for p in rows)-9*total(p.g[2][2] for p in rows if not sum(u[2] for u in p.counts)))
def counts(s):
    for d in sorted({p.degree() for p in s.rows(0)}):
        A,B,C=list(s.rows(0,d)),list(s.rows(1,d)),list(s.rows(1,d[::-1]))
        for f in (lambda p:p.r,lambda p:p.g[1][1]):
            count=lambda rows,j:total(p.degree(1)[j]*f(p) for p in rows); q=total(f(p) for p in A)
            s.eq.append(9*count(A,0)+d[0]*q-10*count(B,0))
            if d[0]<d[1]: s.eq.append(count(B,1)-count(C,1))
            leaf=lambda rows:total(f(p) for p in rows if min(p.degree(1))==1)
            if min(d)>1: s.pos.append(q-9*leaf(A))
            s.pos.extend([q-10*leaf(B),q-10*leaf(C)])
def problem(D,dim,case=''):
    """case 'leaf': at least one of the thirty events is a leaf, so a uniform root is a leaf with probability at least 1/30"""
    s=Elem(); s.build(D); twice.apply(s); marginals.capacity(s); counts(s); d19.apply(s,dimension19=dim,enhanced=True); variance19.apply(s,enhanced=True,cap=cap); coupled.apply(s,dim=dim,cap=cap)
    swapped.apply(s,mode='medium'); swapped_twice.apply(s); pathcov.apply(s,same=False); wedges.apply(s); fastcancel.apply(s); curvature.apply(s); adjacent_mass.apply(s); entry=rootwords.apply(s,dim=dim)
    et={}; G,N=edge_commutator.apply(s,edge_tables=et); rootwords.link(s,entry,G,N); aux=incidence.apply(s,G,N); incidence_projection.apply(s,G,N,aux,entry); pair_charge.apply(s,G,N,et); fan.apply(s,gram=False)
    i=[k for k,x in enumerate(s.pos.tags) if line(x)=='coupled.py:apply:159']; s.pos.tags[i[0]]=('coupled.py:D:159',); s.pos.tags[i[1]]=('coupled.py:Q:159',); assert dict(s.pos[i[0]])[0]==11 and dict(s.pos[i[1]])[0]==81
    if case=='leaf': s.pos.append(30*total(p.r for p in s.rows(0) if min(p.degree())==1)-s.one)
    else: assert not case
    s.base=base(s,G,N); return s
def base(s,G,N):
    """sums over all partners of an event that occur in many conditions"""
    out=[]; m=defaultdict(Form); y=defaultdict(Form)
    for tab in curvature.tables(s): out+=list(tab.values())
    for p in s.rows(1):
        if p.edges: d=p.degree(); m[d].add(p.g[2][2],10); y[d].add(s.var('d19','half_product',tuple(sorted((d,p.degree(1))))),20)
    out+=list(m.values())+list(y.values())
    for tab in (G,N):
        for g in tab.values(): out+=[g[i][j] for i in range(5) for j in range(i,5)]
    return out
def line(t):
    i=0
    while i+1<len(t) and t[i].split(':')[1]=='mass': i+=1
    return t[i]
if __name__=='__main__':
    if sys.argv[1]=='caps': check_caps(); sys.exit()
    t=time.time(); out,dim=sys.argv[1],bool(int(sys.argv[2])); o=dict(a.split('=') for a in sys.argv[3:]); smax,dmax,leaf=int(o.get('sum',10)),int(o.get('deg',9)),int(o.get('leaf',1))
    D=sorted((a,b) for a in range(1,dmax+1) for b in range(1,dmax+1) if a+b<=smax and max(a,b)>1 and (leaf or min(a,b)>1)); s=problem(D,dim,o.get('case','')); print(len(D),'classes, variables',len(s.ids),'blocks',len(s.blocks),'equations',len(s.eq),'inequalities',len(s.pos),'%.0fs'%(time.time()-t),flush=True)
    P=[p for p in s.pairs.values() if p.r]; print('types',len(P),'orbits',len({next(iter(p.r)) for p in P}),'largest blocks',sorted((len(b) for b in s.blocks),reverse=True)[:8])
    from array import array; import numpy as np; assert all(len(x)==len(x.tags) for x in (s.eq,s.pos,s.blocks))
    def rows(rs):
        p,j,v=array('q',[0]),array('i'),array('d')
        for r in rs:
            for i,c in r.items():
                if c: j.append(i); v.append(float(c)); assert type(c) is int and abs(c)<2**53
            p.append(len(j))
        return np.array(p),np.array(j,dtype=np.int32),np.array(v)
    A={}; sizes=[len(b) for b in s.blocks]
    for n,rs in (('eq',s.eq),('pos',s.pos),('blk',(b[i][j] for b in s.blocks for j in range(len(b)) for i in range(j+1))),('base',s.base)): A[n+'_p'],A[n+'_j'],A[n+'_v']=rows(rs)
    np.savez(out+'.npz',sizes=np.array(sizes),**A)
    from coupled import pair_names; lab={}
    for p in P:
        if not p.edges: lab[p.colours[1],pair_names(p,p.colours[1])[0]]=next(iter(p.r))
    pickle.dump(dict(ids=s.ids,pairs={k:(next(iter(p.r)),p.degree(0),p.degree(1)) for k,p in s.pairs.items() if p.r},labels=lab,tags=dict(eq=[line(t) for t in s.eq.tags],pos=[line(t) for t in s.pos.tags],blk=[line(t) for t in s.blocks.tags])),open(out+'.pkl','wb'),protocol=4); import resource; print('done %.0fs'%(time.time()-t),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB')
