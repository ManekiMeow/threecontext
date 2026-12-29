"""Directly computed counterparts of the Gram blocks and of the nonnegative forms of the simplex area.

Vectors live in the span of the events and the state (coefficient vectors); tensor vectors are arrays
indexed by the common neighbours b first, with label products m*[b=c]-1.
"""
import numpy as np
from math import lcm
from collections import defaultdict
from truth import clip

def tensor_gram(ex,V,m):
    """V: list of (m, n+1) arrays."""
    V=np.array(V)                       # k, m, n+1
    K=m*np.eye(m)-1
    W=np.einsum('kbi,ij->kbj',V.conj(),ex.G)
    H=np.einsum('kbj,lcj->kblc',W,V)
    return np.einsum('kblc,bc->kl',H,K).real

def root_vectors(ex,smp):
    A,B,C,x=smp
    S,g=ex.groups(A,B,C,x); S=sorted(S); T=sorted(ex.N(x,C))
    e=ex.eye; I=np.eye(ex.n+1); Px=ex.pmat([x])
    return A,B,C,x,S,T,g,e,I,Px

def plain(ex,smp,labels,kind):
    A,B,C,x,S,T,g,e,I,Px=root_vectors(ex,smp)
    R=ex.f(S); Tv=ex.f(T); PA,PB,PC=ex.Pm[A],ex.Pm[B],ex.Pm[C]
    out=[]
    for v in labels:
        if isinstance(v,tuple):
            s,h,i=v; L=g.get((s,h),[]); w=ex.pmat(L)@R if i else ex.f(L)
        elif kind=='base': w=[e[-1],e[x],R,Tv,PB@e[x],PC@e[x]][v]
        elif v==0: w=(I-Px)@e[-1]
        elif v==2: w=(I-Px)@R
        elif v=='T': w=(I-Px)@Tv
        elif v=='AT': w=PA@(I-Px)@Tv
        elif v=='ACS': w=PA@PC@R
        elif v=='x': w=e[x]
        elif v=='PBx': w=PA@PB@e[x] if kind=='projected' else PB@e[x]
        elif v=='CPBx': w=PC@PB@e[x]
        else: raise KeyError(v)
        out.append(w)
    return out

def tensors(ex,smp,labels,kind):
    """arrays with one coefficient vector for each b in S"""
    A,B,C,x,S,T,g,e,I,Px=root_vectors(ex,smp); m=len(S); PA,PC=ex.Pm[A],ex.Pm[C]
    F=np.array([e[b] for b in S]); H=np.array([ex.pmat([b])@e[x] for b in S]); J=np.array([Px@e[b] for b in S])
    def group(s,h,i):
        w=np.zeros((m,ex.n+1),complex)
        for y in g.get((s,h),[]):
            for q,b in enumerate(S):
                if b in ex.E[y]: w[q]+=ex.pmat([y])@e[b] if i else e[y]/h
        return w
    out=[]
    for v in labels:
        if isinstance(v,tuple): w=group(*v)
        elif kind=='simplex': w={2:F,4:H}[v]
        elif v==2: w=F-J
        elif v=='H': w=H
        elif v=='J': w=J
        elif v=='AH': w=np.array([PA@u for u in H])
        elif v=='CH': w=np.array([PC@u for u in H])
        elif v in ('A1','C0','C1'):
            s,i=int(v[0]=='C'),int(v[1]); w=sum((group(a,h,i) for a,h in g if a==s),np.zeros((m,ex.n+1),complex))
        else: raise KeyError(v)
        out.append(w)
    return out

def weighted(ex,smp,labels):
    A,B,C,x,S,T,g,e,I,Px=root_vectors(ex,smp); m=len(S); G=dict(g); G['x']=[x]
    k=len(labels); M=np.zeros((k,k))
    lam={}
    for v,L in G.items():
        P=ex.pmat(L)
        for b in S: lam[v,b]=ex.ip(P@e[b],P@e[b])/ex.p[b]
    for b in S: lam['rest',b]=1-sum(lam[v,b] for v in G)
    for b in S:
        q=ex.pmat([b])@e[x]
        for j,v in enumerate(labels):
            if v=='edge': continue
            l=lam.get((v,b),0.)
            M[0,0]+=l*ex.ip(q,q); M[0,j]+=l*ex.ip(q,e[b]); M[j,0]+=l*ex.ip(q,e[b]); M[j,j]+=l*ex.p[b]
    # groups which are not in the label list would be lost: check
    assert set(G)<=set(labels),(set(G)-set(labels))
    return m*M

def edges(ex,smp,labels):
    A,B,C,x,S,T,g,e,I,Px=root_vectors(ex,smp)
    col={'z':[ex.z[x,b] for b in S],'X':[10*ex.G[b,x] for b in S],'t':[ex.t[b] for b in S]}
    U=np.array([col[v] for v in labels])
    M=np.zeros((len(labels),)*2)
    for i in range(len(S)):
        for j in range(i):
            w=U[:,i]-U[:,j]; M+=np.outer(w.conj(),w).real
    return M

def block(ex,o,d,labels,kind):
    """average over the roots of degree d in the order o, with the scale used in the model"""
    k=len(labels); M=np.zeros((k,k)); m=d[0]; den=lcm(*range(1,m+1))
    for smp in ex.roots.get((o,d),()):
        if kind in ('base','paths'): M+=10*ex.gram(plain(ex,smp,labels,kind))
        elif kind in ('extended','projected','C'): M+=100*ex.gram(plain(ex,smp,labels,kind))
        elif kind in ('simplex','spread','coupled','labels'): M+=10*den*tensor_gram(ex,tensors(ex,smp,labels,kind),m)
        elif kind=='weighted': M+=10*weighted(ex,smp,labels)
        elif kind=='edges': M+=edges(ex,smp,labels)
        else: raise KeyError(kind)
    return M*ex.wroot(o)

# ------------------------------------------------------------------ residual family
def residual(ex,o,d,tag,b_size):
    """Gram of (Q_b f_b, Q_b(psi,F_S,F_T,f_x)) summed over b, clipped class d; traces and Cauchy slacks"""
    M=np.zeros((5,5)); den=lcm(*range(1,b_size+1)); covered=rest=side_a=0.
    for P in ex.orders[o]:
        A,B,C=P
        for x in A:
            if clip(ex.deg(x,B,C))!=d: continue
            S=ex.N(x,B); T=ex.N(x,C); Z=[b for b in B if (b in S)==tag]
            Phi=[ex.eye[-1],ex.f(S),ex.f(T),ex.eye[x]]
            for b in Z:
                Q=np.eye(ex.n+1)-ex.pmat(ex.E[b])
                M+=ex.gram([Q@ex.eye[b]]+[Q@v for v in Phi])
            # variance forms: sum over y of the spread of g_y^* f_b over b in Z cap N_B(y)
            def spread(Y):
                tot=0
                for y in Y:
                    L=[b for b in Z if b in ex.E[y]]
                    if L:
                        v=ex.G[y,L]/np.sqrt(ex.p[y]); tot+=(abs(v-v.mean())**2).sum()
                return tot
            covered+=spread(T); rest+=spread(set(C)-T); side_a+=spread(set(A)-{x})
    w=10*ex.wroot(o)
    return M*w,den*covered*w,den*rest*w,den*side_a*w

# ------------------------------------------------------------------ scatter family
def scatter_lists(ex,o,dest,key):
    a,b,c=o
    for smp in ex.swaps.get(((a,c,b),1,key) if dest else (o,0,key),()):
        if dest: A,C,B,x,y=smp
        else: A,B,C,x,y=smp
        if y in ex.E[x]: continue
        yield A,B,C,x,y
def scatter(ex,o,dest,key,hit):
    """four slacks of one cell: spread of the amplitudes, and the three products"""
    a,b,c=o; v=np.zeros(4)
    for A,B,C,x,y in scatter_lists(ex,o,dest,key):
        L=ex.N(y,B); L=list(L&ex.E[x] if hit else L-ex.E[x])
        u=np.sqrt(10)*ex.G[y,L]/np.sqrt(ex.p[y]); z=ex.z[y,L]; t=ex.t[L]
        v+=[sum(abs(u[i]-u[j])**2 for i in range(len(L)) for j in range(i)),((10-9*t)*z).sum(),(10-9*ex.t[y])*z.sum(),((10-9*t)*(1-z)).sum()]
    return v/(len(ex.orders[o])*a*(c if dest else a-1))
def budget(ex,o,dest,key):
    a,b,c=o; tot=0
    if dest:
        for A,B,C,x,y in scatter_lists(ex,o,1,key): tot+=(10-9*ex.t[y])*(1-ex.z[y,list(ex.N(y,B))].sum())
        return tot/(len(ex.orders[o])*a*c)
    e,h,d=key; flip=((a,c,b),(e[::-1],h[::-1],d[::-1]))
    # average of one order; the two lists towards B and C of the same physical pair
    for A,B,C,x,y in scatter_lists(ex,o,0,key):
        tot+=(10-9*ex.t[y])*(1-ex.z[y,list(ex.N(y,B)|ex.N(y,C))].sum())
    return tot/(len(ex.orders[o])*a*(a-1))

# ------------------------------------------------------------------ energy scalars
def zrest(ex,o,d):
    tot=0
    for A,B,C,x in ex.roots.get((o,d),()):
        for b in ex.N(x,B): tot+=ex.p[x]*ex.z[x,b]*(1-ex.z[b,list(ex.E[b])].sum())
    return 10*tot*ex.wroot(o)
def exchange(ex,o,den):
    """six forms: for A, C, rest: 10 den (sum Z - sum p_b q/d_A(b)), 10 sum q_A q - 90 sum Z"""
    low=np.zeros(3); up=np.zeros(3); Zs=np.zeros(3)
    for A,B,C in ex.orders[o]:
        for b in B:
            qa=ex.z[b,list(ex.N(b,A))].sum(); qc=ex.z[b,list(ex.N(b,C))].sum(); q=np.array([qa,qc,1-qa-qc])
            low+=ex.p[b]*q/len(ex.N(b,A)); up+=qa*q
            for x in ex.N(b,A): Zs+=ex.p[x]*ex.z[x,b]*q
    n=len(ex.orders[o]); out=[]
    for i in range(3): out+= [10*den*(Zs[i]-low[i])/n,(10*up[i]-90*Zs[i])/n]
    return out
