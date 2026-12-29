"""Second moments of the integer numbers of neighbours per degree type: linear in the pair frequencies."""
import numpy as np, itertools, random, pickle, sys
from collections import defaultdict
def moments(P,val):
    """P: pairs of the model, val(form) -> frequency. Index: ('u',(dB,dC)) indicator of the type of v in A; ('B',t), ('C',t) neighbours of type t=(degree back to A, degree to the other)."""
    M=defaultdict(float); f=defaultdict(float)
    def put(a,b,x):
        M[a,b]+=x
        if a!=b: M[b,a]+=x
    sw=lambda a:({'u':'u','B':'C','C':'B'}[a[0]],a[1][::-1] if a[0]=='u' else a[1])
    for (c,e,n),v in P.items():
        r=val(v[0])
        if not r: continue
        d0,d1=v[1],v[2]
        if c==(0,0):
            f[d0]+=r; m=n[1][2]
            if m: M[('B',d0),('B',d1)]+=9*r*m
        elif e:
            a,b=('u',d0),('B',d1); put(a,b,10*r); put(sw(a),sw(b),0.)
        else:
            m=n[2][2]
            if m: a,b=('B',d0[::-1]),('C',d1[::-1]); M[a,b]+=10*r*m
    for t,x in f.items(): M[('u',t),('u',t)]+=x; M[('B',t),('B',t)]+=x*t[0]
    idx=sorted({a for k in M for a in k}|{sw(a) for k in M for a in k}); ix={a:i for i,a in enumerate(idx)}; n_=len(idx); A=np.zeros((n_,n_))
    for (a,b),x in M.items(): A[ix[a],ix[b]]+=x
    # B-C part was entered once per ordered pair of roots; symmetrise, then apply the exchange of the two other contexts
    s=np.array([ix[sw(a)] for a in idx]); W=A.copy()
    # BB block already holds ordered pairs; copy to CC; uB block to uC
    for a in idx:
        for b in idx:
            if a[0]=='C' and b[0]=='C': W[ix[a],ix[b]]=A[ix[sw(a)],ix[sw(b)]]
            if a[0]=='u' and b[0]=='C': W[ix[a],ix[b]]=W[ix[b],ix[a]]=A[ix[sw(a)],ix[sw(b)]]
            if a[0]=='B' and b[0]=='C': W[ix[a],ix[b]]=W[ix[b],ix[a]]=A[ix[a],ix[b]]
    return idx,(W+W.T)/2,s
def graph_moments(g):
    """the same matrix computed directly from a bitmask graph, averaged over v and the six orders of the contexts"""
    bc=int.bit_count; M=defaultdict(float)
    for A,B,C in itertools.permutations(range(3)):
        for v in range(10*A,10*A+10):
            q=defaultdict(int); q['u',(bc(g.n[v][B]),bc(g.n[v][C]))]=1
            for w in range(10):
                if g.n[v][B]>>w&1: q['B',(bc(g.n[10*B+w][A]),bc(g.n[10*B+w][C]))]+=1
                if g.n[v][C]>>w&1: q['C',(bc(g.n[10*C+w][A]),bc(g.n[10*C+w][B]))]+=1
            for a,x in q.items():
                for b,y in q.items(): M[a,b]+=x*y/60
    return M
if __name__=='__main__':
    from hull import *; from cg import Gr,classes
    d,r=target_full(S+'runs/d19_A.npz','A'); P=d['pairs']; keys=pickle.load(open('f509b.pkl','rb'))[3]
    g=Gr.__new__(Gr); g.n=[list(x) for x in keys[5]]; f=g.freq(); 
    class V(dict): pass
    Q={k:(f.get(k,0.),v[1],v[2]) for k,v in P.items()}; idx,M,s=moments(Q,lambda x:x); D=graph_moments(g); ix={a:i for i,a in enumerate(idx)}
    print('check on a genuine graph: largest difference',max([abs(M[ix[a],ix[b]]-x) for (a,b),x in D.items()]+[abs(M[i,j]-D.get((idx[i],idx[j]),0)) for i in range(len(idx)) for j in range(len(idx))]),'entries',len(D))
    for b in 'AB':
        d,r=target_full(S+f'runs/d19_{b}.npz',b); val=lambda fm:sum(c*r.get(i,0) for i,c in fm.items()); idx,M,s=moments(d['pairs'],val); w=np.linalg.eigvalsh(M); print(b,'size',M.shape,'smallest eigenvalues',w[:6],'largest',w[-3:])
