"""Direct count of the correlation inequality of joint_corr_any.py:91 on maximal graphs, and its parts.

For each physical order and each (lambda,k): S1=2 sum R(i,j), S2=2 sum C(m_A,2) W, S3=sum P(i,v), all from the graph.
Pointwise: R(i,j) <= sum of W over pairs of V plus sum F(z_v), and sum_j F(z_v(i,j)) <= P(i,v), sum_j C(z,3) <= u C(h,3).
Then the average over the physical orders is compared with the row of the model.
"""
import sys, time, numpy as np
from itertools import combinations, permutations
from math import comb
from collections import defaultdict
import capture, truth
from truth import load, formal
GRID=[(1,2),(1,4),(1,5),(2,-4),(2,-2),(2,0)]
def F(l,z): return 0 if z<3 else (z*(z-1) if l==1 else 4)
def complete(E,a,b,X,Y):
    """is there a complete a x b block between X (a events) and Y (b events)"""
    return any(len(set.intersection(*(set(E[i]&Y) for i in I)))>=b for I in combinations(sorted(X),a))
def count(E,P,d,e,f,twotens,l,k,stat):
    A,B,C=map(frozenset,P); a,b,c=map(len,P)
    N=lambda i,X:E[i]&X
    S1=S2=S3=0
    fl=defaultdict(int)
    for i,j in combinations(P[0],2):
        V=N(i,B)&N(j,B); m=len(V)
        if m<3: continue
        L=max(0,*(c-len(N(x,C))-(len(N(x,B))-m)*f for x in (i,j)))
        reached={v for v in C if V&E[v]}; assert len(reached)>=L
        R=k*comb(m,2)+(4*L if l==2 else 2*max(0,2*L-m*f) if m==3 else m*max(0,L-f))
        W=sum(max(0,k+l*(len(N(u,C))+len(N(w,C)))-4*len(E[u]&E[w]&C)) for u,w in combinations(V,2))
        z=[len(V&E[v]) for v in C]; add=sum(F(l,q) for q in z)
        assert W+add>=R; stat['pairs']+=1; stat['tight']=min(stat['tight'],W+add-R)
        S1+=2*R
        for v in C:
            q=len(V&E[v])
            for x in (i,j): fl[x,v]+=F(l,q)
    for u,w in combinations(P[1],2):
        S2+=2*comb(len(E[u]&E[w]&A),2)*max(0,k+l*(len(N(u,C))+len(N(w,C)))-4*len(E[u]&E[w]&C))
    for i in P[0]:
        for v in P[2]:
            H=N(i,B)&E[v]; h=len(H); Z=min(h,d-1); p=0
            if Z>=3:
                assert v not in E[i]
                n=a-1-len(N(v,A)); I=min(n*Z,h*(e-1)); u=max(0,e-2)
                if twotens: u=min(u,1 if max(d,e)<=4 else 2)
                t=sum(comb(len(H&E[j]),3) for j in A if j!=i); assert t<=u*comb(h,3); stat['triples']=max(stat['triples'],t)
                q,r=divmod(I,Z)
                p=min(q*Z*(Z-1)+F(1,r),6*u*comb(h,3)) if l==1 else 4*min(I//3,n,u*comb(h,3))
            assert fl[i,v]<=p,(i,v,fl[i,v],p); stat['marks']+=p>0
            S3+=p
    return S1,S2,S3
if __name__=='__main__':
    case,fns=sys.argv[1],sys.argv[2:]; t0=time.time()
    s=capture.build(case); rows=capture.rows_by_source()['joint_corr_any.py',91,'P']; names={i:k for k,i in s.ids.items()}
    def top(w,k): return max(p.degree()[k] for p in s.views[w].rows(0))
    assert len(rows)==18
    rng=np.random.default_rng(3); used=skipped=0; worst=1e9; stat=defaultdict(int); stat['tight']=10**9; maxerr=0; least=defaultdict(lambda:1e9)
    for fn in fns:
        for E in load(fn):
            tens=[frozenset(range(10)),frozenset(range(10,20))]
            K=3 if case=='34' else 4
            if complete(E,3,K,*tens) or complete(E,3,K,*tens[::-1]): skipped+=1; continue
            ex=formal(E,rng,zero=0)
            if ex is None: continue
            assert ex.maximal(); used+=1; r=0
            for o in s.views:
                a,b,c=o; d,e,f=top(o,0),top((b,a,c),0),top((b,a,c),1)
                for l,k in GRID:
                    tot=0; L=ex.orders[o]
                    for P in L:
                        S1,S2,S3=count(ex.E,P,d,e,f,a==b==10,l,k,stat); assert S1<=S2+S3; tot+=S2+S3-S1
                        least[l,k]=min(least[l,k],S2+S3-S1)
                    v=sum(q*ex.val(names[i]) for i,q in rows[r].items()); r+=1
                    maxerr=max(maxerr,abs(v-tot/len(L)))
            assert r==18
    print(case,"degree caps",{o:(top(o,0),top((o[1],o[0],o[2]),0),top((o[1],o[0],o[2]),1)) for o in s.views})
    print(case,'graphs',used,'left out because of a forbidden block',skipped,'rows compared',18*used,'largest difference',maxerr,'least slack per order',dict(least),dict(stat),round(time.time()-t0,1))
