"""Triples (pair of events of one context, common neighbour with its degree type): are they consistent with the pair frequencies of a relaxed point?
T(beta,{s,s'},t): pairs u,u' in X of types s,s' (degrees to Z, to Y) with beta common neighbours in Y, and a common neighbour z in Z of type t (degrees to X, to Y)."""
import sys; from hull import *; from math import comb; from scipy.optimize import linprog; from scipy import sparse; U=lambda a,b:(a,b) if a<=b else (b,a)
def marginals(P,val):
    M=defaultdict(float); fr=defaultdict(float); e=defaultdict(float); I2=defaultdict(float)
    for (c,ed,n),v in P.items():
        r=val(v[0])
        if not r: continue
        d0,d1=v[1],v[2]
        if c==(0,0): fr[d0]+=10*r; M[n[2][2],U(d0,d1)]+=45*r*n[1][2]
        elif ed: e[d0,d1]+=100*r
        elif n[2][2]>1: I2[d0[::-1]]+=100*r*comb(n[2][2],2)
    return M,fr,e,I2
def check(M,fr,e,I2,show=True):
    types=sorted(t for t in fr if fr[t]>1e-12); keys=[(k,t) for k in M if M[k]>1e-12 for t in types if t[0]>1 and all(e.get((s,t),0)>0 for s in k[1])]; ix={k:i for i,k in enumerate(keys)}; rows=[]; rhs=[]; nm=[]
    a=defaultdict(dict)
    for (k,t),i in ix.items():
        b,(s,w)=k; a['pair',k][i]=1; a['number',t][i]=1; 
        if b: a['third',t][i]=b
        a['edge',s,t][i]=a['edge',s,t].get(i,0)+1; a['edge',w,t][i]=a['edge',w,t].get(i,0)+1
    R={}
    for k,x in M.items():
        if x>1e-12: R['pair',k]=x
    for t in types: R['number',t]=fr[t]*comb(t[0],2); R['third',t]=I2.get(t,0)
    for (s,t),x in e.items(): R['edge',s,t]=x*(t[0]-1)
    names=sorted(R,key=str); m=len(names); n=len(keys); I=[];J=[];V=[]
    for q,nme in enumerate(names):
        for i,c in a.get(nme,{}).items(): I.append(q);J.append(i);V.append(c)
    A=sparse.csr_matrix((V,(I,J)),shape=(m,n)); b=np.array([R[x] for x in names]); w=np.array([1. for x in names])
    q=linprog(np.r_[np.zeros(n),w,w],A_eq=sparse.hstack([A,sparse.eye(m),-sparse.eye(m)]).tocsr(),b_eq=b,bounds=(0,None),method='highs'); y=q.eqlin.marginals
    if show:
        print('variables',n,'rows',m,'total violation %.6f'%q.fun); o=np.argsort(-abs(y*b))
        print('   largest residuals',[(names[i],round(float(q.x[n+i]-q.x[n+m+i]),3),'of',round(float(b[i]),2)) for i in np.argsort(-abs(q.x[n:n+m]-q.x[n+m:]))[:14]])
    return q.fun,dict(zip(names,y)),q
if __name__=='__main__':
    d=pickle.load(open('none.pkl','rb')); keys=pickle.load(open('f509b.pkl','rb'))[3]
    for q in (3,700,2000):
        g=Gr.__new__(Gr); g.n=[list(x) for x in keys[q]]; f=g.freq(); print('genuine graph',q,end=' '); check(*marginals({k:(f.get(k,0.),v[1],v[2]) for k,v in d['pairs'].items()},lambda x:x))
    for b in 'AB':
        d,r=target_full(S+f'runs/d19_{b}.npz',b); print('relaxed point',b,end=' '); check(*marginals(d['pairs'],lambda f:max(0,sum(c*r.get(i,0) for i,c in f.items()))))
