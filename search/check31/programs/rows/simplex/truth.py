"""Values of the coordinates of the joint model on one labelled example, from their definitions.

An example is (contexts, neighbour sets, Hermitian Gram matrix of f_1..f_n and the state), state last,
squared norm of the state one. The form may be indefinite. All averages run over the physical orders with
the requested sizes, a uniform root, and for pairs a uniform partner. Written independently of control_*.py.
"""
import numpy as np
from itertools import permutations
from functools import lru_cache
from collections import defaultdict

SCALE={'r':1,'t':2,'q':1,'w':2,'m':16,'y':16,'K':1,'U':1,'C':1,'diag':1,'diag_mix':1,'X':1,'k':4,'B':16,
       'qm':16,'qm_other':16,'mass2':128,'mass_mix':128}

def clip(d): return tuple(min(4,max(3,i)) for i in d)

class Example:
    def __init__(self,ctx,E,G):
        self.ctx=[tuple(c) for c in ctx]; self.E=[frozenset(e) for e in E]; self.n=len(E)
        self.G=np.asarray(G,dtype=complex); self.G=self.G/self.G[-1,-1].real
        self.p=self.G.diagonal().real[:-1].copy(); self.t=10*self.p
        n=self.n
        assert abs(self.G-self.G.conj().T).max()<1e-12
        for c in self.ctx:
            assert np.abs(self.G[list(c)].sum(0)-self.G[-1]).max()<1e-9
            for i in c:
                for j in c:
                    if i!=j: assert abs(self.G[i,j])<1e-12
        for i in range(n):
            for j in range(n):
                if i!=j and j not in self.E[i]: assert abs(self.G[i,j])<1e-12,(i,j,self.G[i,j])
                if j in self.E[i]: assert not self.E[i]&self.E[j]
        self.orders=defaultdict(list)
        for q in permutations(range(3)):
            P=tuple(self.ctx[k] for k in q); self.orders[tuple(map(len,P))].append(P)
        self.S={c:frozenset(c) for c in self.ctx}
        self.z=np.abs(self.G[:n,:n])**2/np.outer(self.p,self.p)
        # full projections in coefficient space
        self.Pm={}
        for c in self.ctx: self.Pm[c]=self.pmat(c)
        self.eye=np.eye(n+1)
        J=np.zeros((n+1,n+1),complex); J[n]=self.G[n]
        S=2*sum(self.Pm.values())-3*np.eye(n+1)-3*J; self.S2=S@S
        self.classes()
    def pmat(self,X):
        M=np.zeros((self.n+1,self.n+1),complex); X=list(X)
        if X: M[X]=self.G[X]/self.p[X][:,None]
        return M
    def f(self,X):
        v=np.zeros(self.n+1,complex); v[list(X)]=1; return v
    def ip(self,u,v): return (u.conj()@self.G@v).real
    def gram(self,V):
        V=np.array(V).T   # columns
        return (V.conj().T@self.G@V).real
    def N(self,i,c): return self.E[i]&self.S[c]
    def deg(self,i,b,c): return len(self.N(i,b)),len(self.N(i,c))
    def maximal(self):
        for a in range(3):
            for b in range(a):
                for i in self.ctx[a]:
                    for j in self.ctx[b]:
                        if (j in self.E[i])==bool(self.E[i]&self.E[j]): return False
        return True
    def classes(self):
        self.roots=defaultdict(list); self.pairs=defaultdict(list); self.swaps=defaultdict(list)
        for o,L in self.orders.items():
            for P in L:
                A,B,C=P
                for i in A:
                    d=self.deg(i,B,C); self.roots[o,d].append((*P,i))
                    for dest in (0,1):
                        for j in P[dest]:
                            if i==j: continue
                            cnt=[]
                            for X in P:
                                Y=self.S[X]-{i,j}; a=Y&self.E[i]; b=Y&self.E[j]; cnt.append((len(a-b),len(b-a),len(a&b)))
                            e=j in self.E[i]
                            self.pairs[o,dest,e,tuple(cnt)].append((*P,i,j))
                            if dest==0:
                                k=(self.deg(j,B,C),(len(self.E[i]&self.E[j]&self.S[B]),len(self.E[i]&self.E[j]&self.S[C])),clip(d))
                            else:
                                k=((0,len(self.N(j,C))),(len(self.E[i]&self.E[j]&self.S[C]),),clip(d))
                            self.swaps[o,dest,k].append((*P,i,j))
    def wroot(self,o): return 1/(len(self.orders[o])*o[0])
    def wpair(self,o,dest): return 1/(len(self.orders[o])*o[0]*(o[1] if dest else o[0]-1))
    # ---- pair vectors in the order psi, f_i, f_j, cells, projections
    def pairvec(self,colours,counts,smp):
        A,B,C,i,j=smp; P=(A,B,C)
        V=[self.eye[-1],self.eye[i],self.eye[j]]; cells=[]
        for a in range(3):
            for m in (1,2,3):
                if counts[a][m-1]:
                    Y=[y for y in P[a] if y not in (i,j) and (int(y in self.E[i])+2*int(y in self.E[j]))==m]
                    assert len(Y)==counts[a][m-1]
                    cells.append((a,m,Y)); V.append(self.f(Y))
        proj=[]
        for a,m,Y in cells:
            if a in colours: continue
            for r in (0,1):
                if m>>r&1:
                    v=np.zeros(self.n+1,complex); v[Y]=self.G[Y,(i,j)[r]]/self.p[Y]; proj.append((r,a,m)); V.append(v)
        return V,cells,proj
    @lru_cache(None)
    def pairgram(self,o,dest,edge,counts):
        L=self.pairs.get((o,dest,edge,counts))
        if not L: return None
        tot=0
        for smp in L: tot=tot+self.gram(self.pairvec((0,dest),counts,smp)[0])
        return 10*tot*self.wpair(o,dest), len(L)*self.wpair(o,dest)
    def words(self,P,i): return None
    @lru_cache(None)
    def nine(self,o,d):
        """Averaged Grams (scale 1) of the nine vectors, of their A projections."""
        T=np.zeros((9,9)); Q=np.zeros((9,9))
        for A,B,C,i in self.roots.get((o,d),()):
            x=self.eye[i]; n=self.f(self.N(i,B)); m=self.f(self.N(i,C)); b=self.Pm[B]@x; c=self.Pm[C]@x
            X=[x,n,m,b,c,self.Pm[C]@n,self.Pm[B]@m,self.Pm[C]@b,self.Pm[B]@c]
            T+=self.gram(X); Q+=self.gram([self.Pm[A]@v for v in X])
        w=self.wroot(o); return T*w,Q*w
    @lru_cache(None)
    def edge5(self,o,d,h):
        """pairs i in A, j in B adjacent: Gram of (g_j*g_i, rho, U_j, V_j, z_j)"""
        M=np.zeros((5,5))
        for A,B,C,i in self.roots.get((o,d),()):
            for j in self.N(i,B):
                if self.deg(j,A,C)!=h: continue
                M+=self.five(A,B,C,i,j)
        return M*self.wpair(o,1)
    def five(self,A,B,C,i,j):
        x=self.eye[i]/np.sqrt(self.p[i]); gj=self.G[j]/np.sqrt(self.p[j])
        u=self.Pm[B]@x; v=self.Pm[C]@x
        c=np.array([gj@x,np.sqrt(self.p[i]*self.p[j]),gj@(u-self.Pm[A]@u),gj@(v-self.Pm[A]@v),gj@(self.Pm[C]@u)])
        return np.outer(c.conj(),c).real
    @lru_cache(None)
    def rootdata(self,o,d):
        S=defaultdict(float)
        for A,B,C,i in self.roots.get((o,d),()):
            x=self.eye[i]; nB,nC=list(self.N(i,B)),list(self.N(i,C)); p=self.p[i]; t=10*p
            q=self.z[i,nB].sum(); q1=self.z[i,nC].sum(); m=10*self.p[nB].sum(); l=10*self.p[nC].sum()
            for k,v in dict(r=1,t=t,q=q,w=q*t,m=m,y=t*m,diag=q*q,diag_mix=q*q1,qm=q*m,qm_other=q*l,mass2=m*m,mass_mix=m*l,second=t*t).items(): S[k]+=v
            u=self.Pm[B]@x; v=self.Pm[C]@x
            S['K']+=self.ip(self.Pm[A]@u,u)/p; S['U']+=self.ip(self.Pm[A]@u,v)/p; S['C']+=self.ip(self.Pm[C]@u,u)/p
            S['X']+=self.ip(self.Pm[C]@u,self.Pm[B]@v)/p
            Tg=self.S2@(x/np.sqrt(p)); de=1-9*p
            S['k']+=self.ip(Tg,self.Pm[A]@u)/np.sqrt(p)-de*q; S['B']+=self.ip(self.Pm[A]@Tg,self.Pm[A]@Tg)-de*de
        w=self.wroot(o); return {k:v*w for k,v in S.items()}
    # ---- coordinate by name
    def val(self,name):
        v=self._val(name)
        return float(v)
    def _val(self,name):
        k=name[0]
        if name[:2]==('spectral','root'): self.rootdata(name[3],name[4]); assert name[2] in SCALE or name[2]=='second',name
        if isinstance(k,tuple):
            o=k
            if isinstance(name[1],tuple):
                (col,edges,counts),suf=name[1],name[2:]
                R=self.pairgram(o,col[1],bool(edges),counts)
                if R is None: return 0.
                M,r=R
                if suf==('r',): return r
                if len(suf)==1 and isinstance(suf[0],int): return M[suf[0]+1,suf[0]+1]
                if suf==('x',): return M[1,2]
                if isinstance(suf[0],int): return M[suf[0],suf[1]]
                cells=[(a,m) for a in range(3) for m in (1,2,3) if counts[a][m-1]]
                proj={}; v=3+len(cells)
                for a,m in cells:
                    if a in col: continue
                    for r0 in (0,1):
                        if m>>r0&1: proj[r0,a,m]=v; v+=1
                if suf[0]=='norm':
                    a,m=cells[suf[2]-3]; q=proj[suf[1],a,m]; return M[q,q]
                if suf[0]=='cross': return M[proj[0,suf[1],3],proj[1,suf[1],3]]
                if suf[0]=='entry': return M[suf[1],suf[2]]
                raise KeyError(name)
            if name[1]=='energy':
                counts=name[2]; L=self.pairs.get((o,1,True,counts),())
                return 10*sum(abs(self.G[j,i])**2/self.p[j] for *_,i,j in L)*self.wpair(o,1)
            if name[1]=='twice':
                T,_=self.nine(o,name[2]); j,l=name[3]
                return 10*(T[j,l+4] if l<5 else T[j,l])
            raise KeyError(name)
        if k=='moment':
            if name[1]==(): return 1.
            raise KeyError(name)
        if k=='joint':
            if name[1]=='half_second':
                o,d=name[2]; return self.rootdata(o,d).get('second',0)/2
            o,dest,e,counts=name[2]; L=self.pairs.get((o,dest,e,counts),()); w=self.wpair(o,dest)
            if name[1]=='square': return w*sum(self.z[i,j] for *_,i,j in L)
            if name[1]=='half_product': return w*sum(self.t[i]*self.t[j]/2 for *_,i,j in L)
        if k in ('wedge_fourth','path_edge'):
            o,dest,e,counts=name[1]; L=self.pairs.get((o,dest,e,counts),()); w=self.wpair(o,dest)
            if k=='path_edge': return w*sum(100*abs(self.G[i,j])**2 for *_,i,j in L)
            return w*sum(self.z[i,j]**2 for *_,i,j in L)
        if k=='wedge_second':
            _,o,d,e=name
            return self.wpair(o,1)*sum(self.t[i]**2 for A,B,C,i in self.roots.get((o,d),()) for j in self.N(i,B) if self.deg(j,A,C)==e)
        if k=='spectral':
            if name[1]=='root': return self.rootdata(name[3],name[4]).get(name[2],0)/SCALE[name[2]]
            if name[1]=='word':
                _,_,o,d,w=name; tot=0
                for A,B,C,i in self.roots.get((o,d),()):
                    v=self.eye[i]
                    for c in reversed(w): v=self.Pm[(A,B,C)['abc'.index(c)]]@v
                    tot+=self.ip(self.eye[i],v)/self.p[i]
                return tot*self.wroot(o)
            raise KeyError(name)
        if k=='inc_A': return self.nine(name[1],name[2])[1][name[3],name[4]]
        if k=='inc_edge': return self.edge5(name[1],name[2],name[3])[name[4],name[5]]
        if k=='swap':
            _,o,dest,key,kind=name; tot=0
            for A,B,C,i,j in self.swaps.get((o,dest,key),()):
                g=lambda X:self.G[j,list(self.N(i,X))].sum()/np.sqrt(self.p[j])
                if kind=='norm': tot+=abs(g(C if dest else B))**2
                else: tot+=(np.conj(g(B))*g(C)).real
            return 10*tot*self.wpair(o,dest)
        if k=='scatter':
            _,o,dest,key,hit,kind=name; a,b,c=o; tot=0
            for smp in self.swaps.get(((a,c,b),1,key) if dest else (o,0,key),()):
                if dest: A,C,B,x,y=smp
                else: A,B,C,x,y=smp
                if y in self.E[x]: continue
                L=self.N(y,B); L=list(L&self.E[x] if hit else L-self.E[x])
                tot+=(10*abs(self.G[y,L])**2/self.p[y]).sum() if kind=='energy' else self.z[y,L].sum()
            return tot/(len(self.orders[o])*a*(c if dest else a-1))
        if k=='residual':
            _,o,d,tag=name; tot=0
            for P in self.orders[o]:
                A,B,C=P
                for x in A:
                    if clip(self.deg(x,B,C))!=d: continue
                    for b in B:
                        if (b in self.E[x])==tag: tot+=sum(abs(self.G[y,b])**2/self.p[y] for y in self.N(b,A))
            return 10*tot*self.wroot(o)
        if k=='simplex': return self.simplex(name[1],name[2]).get(name[3:],0.)
        if k=='simplex_energy': return self.energy(name[1],name[2]).get(name[3:],0.)
        if k=='rect_mix':
            return self.wroot(name[1])*sum(self.t[b]*10*self.G[b,i].real for A,B,C,i in self.roots.get((name[1],name[2]),()) for b in self.N(i,B))
        raise KeyError(name)
    def groups(self,A,B,C,x):
        """(side,h) -> events y of A minus x or of C with h common B neighbours with x, h>0"""
        S=self.N(x,B); g=defaultdict(list)
        for side,J in ((0,A),(1,C)):
            for y in J:
                if y==x: continue
                h=len(S&self.E[y])
                if h: g[side,h].append(y)
        return S,g
    @lru_cache(None)
    def simplex(self,o,d):
        out=defaultdict(float)
        for A,B,C,x in self.roots.get((o,d),()):
            S,g=self.groups(A,B,C,x); R=self.f(S)
            X={}
            for k,L in g.items():
                X[k,0]=self.f(L); X[k,1]=self.pmat(L)@R
                out[(*k,'norm')]+=self.ip(X[k,1],X[k,1])
                out[(*k,'energy')]+=sum(abs(self.G[y,b])**2/self.p[y] for y in L for b in S)
            for (s,h) in g:
                for (u,l) in g:
                    if s==0 and u==1:
                        for i in (0,1):
                            for j in (0,1): out[h,l,i,j]+=self.ip(X[(s,h),i],X[(u,l),j])
        w=10*self.wroot(o); return {k:v*w for k,v in out.items()}
    @lru_cache(None)
    def energy(self,o,d):
        out=defaultdict(float)
        for A,B,C,x in self.roots.get((o,d),()):
            S,g=self.groups(A,B,C,x); g=dict(g); g['x']=[x]; R=self.f(S); V=self.Pm[B]@self.eye[x]
            for k,L in g.items():
                for b in S: out[k,'D']+=self.G[b,x].real*self.z[b,L].sum()
                out[k,'U']+=self.ip(V,self.pmat(L)@R)
            for j,J in enumerate((A,C)):
                for b in S: out[j,'Z']+=self.p[x]*self.z[x,b]*self.z[b,list(self.N(b,J))].sum()
        w=10*self.wroot(o); return {k:v*w for k,v in out.items()}

def formal(E,rng,sizes=(10,10,11),zero=0.05,real=False):
    """Random formal data on a given graph: complex, state equations in all contexts, no positivity."""
    ctx=[]; k=0
    for s in sizes: ctx.append(tuple(range(k,k+s))); k+=s
    n=k; G=np.zeros((n+1,n+1),complex); p=np.zeros(n)
    for c in ctx:
        q=rng.uniform(.6,1.4,len(c)); p[list(c)]=q/q.sum()
    for i in range(n): G[i,i]=G[i,n]=G[n,i]=p[i]
    G[n,n]=1
    for u in range(3):
        for v in range(u):
            A,B=ctx[v],ctx[u]; edges=[(i,j) for i in A for j in B if j in E[i]]
            x=rng.normal(size=len(edges))*.1+.03+(0 if real else 1j*rng.normal(size=len(edges))*.1)
            free=[]
            keep=rng.random(len(edges))>=zero
            M=np.zeros((len(A)+len(B),len(edges)))
            for k,(i,j) in enumerate(edges):
                if keep[k]: M[A.index(i),k]=1; M[len(A)+B.index(j),k]=1
            x[~keep]=0
            rhs=np.array([p[i] for i in A]+[p[j] for j in B])
            dx,*_=np.linalg.lstsq(M,rhs-M@x,rcond=None)
            x=x+dx; x[~keep]=0
            if np.abs(M@x-rhs).max()>1e-10: return None
            for (i,j),w in zip(edges,x): G[i,j]=w; G[j,i]=np.conj(w)
    return Example(ctx,E,G)

def load(fn):
    out=[]
    for line in open(fn):
        E=[set() for _ in range(31)]
        for t in line.split():
            i,j=map(int,t.split('-')); E[i].add(j); E[j].add(i)
        out.append(E)
    return out
if __name__=='__main__':
    import time
    rng=np.random.default_rng(5)
    E=load('g_7.txt')[0] if False else load('g_5.txt')[0]
    t=time.time(); ex=formal(E,rng); print(ex.maximal(),len(ex.pairs),{o:len(v) for o,v in ex.orders.items()},round(time.time()-t,2))
