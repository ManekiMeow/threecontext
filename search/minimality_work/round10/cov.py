"""How much does a relaxed point mix different graphs? Covariance of counts that are constant in one realization."""
import sys; import os; R=os.environ['DEGREE30']; sys.path.insert(0,R); sys.setrecursionlimit(10000)
import numpy as np; from fractions import Fraction as F; from whole import problem
W={'A':dict(dimension19=True,negative_window=(F(0),F(1))),'B':dict(dimension19=True,negative_window=(F(1),F(3,2)))}
def point(kind,path):
    s=problem(**W[kind]); x=np.load(path)['x']; print(kind,'variables',len(s.ids),'point',x.shape,'eps %.2e'%x[-1]); return s,x
def analyse(s,x,tag=''):
    idx=lambda i:i-1 if False else i
    val=lambda f: sum(c*x[i] for i,c in f.items())
    U=lambda d:tuple(sorted(d)); T=sorted({p.degree() for p in s.rows(0)}); K=sorted({U(d) for d in T}); ix={k:i for i,k in enumerate(K)}
    n=np.zeros(len(K)); M=np.zeros((len(K),len(K))); m=np.zeros(len(K)); 
    for d in T:
        A=list(s.rows(0,d)); q=sum(val(p.r) for p in A); a=ix[U(d)]; n[a]+=30*q; M[a,a]+=30*q
        for p in A: M[a,ix[U(p.degree(1))]]+=30*9*val(p.r)
        for fam in (s.rows(1,d),s.rows(1,d[::-1])):
            for p in fam: M[a,ix[U(p.degree(1))]]+=30*10*val(p.r)
    print(tag,'events',n.sum(),'asymmetry of M',abs(M-M.T).max(),'row sums/30/n ok',abs(M.sum(1)-30*n).max())
    M=(M+M.T)/2; C=M-np.outer(n,n); w,V=np.linalg.eigh(C)
    low=np.array([min(k)<=2 for k in K],float); deg=np.array([sum(k) for k in K],float)/2
    for nm,f in (('low events',low),('edges',deg),('degree-7 or singleton',np.array([min(k)==1 or max(k)==7 for k in K],float)),('events with total degree >=8',np.array([sum(k)>=8 for k in K],float)),('events (3,3)',np.array([k==(3,3) for k in K],float))): print('  %-28s mean %.3f  standard deviation %.3f'%(nm,f@n,max(0,f@C@f)**.5))
    print('  total variance %.2f, leading eigenvalues'%np.trace(C),np.round(w[::-1][:6],2),'smallest',np.round(w[:2],4))
    for j in (1,2):
        v=V[:,-j]; v=v/abs(v).max(); o=np.argsort(-abs(v))[:9]; print('  direction',j,[(K[i],round(float(v[i]),2),'n=%.2f'%n[i]) for i in o])
    print('  types',[(k,round(float(n[ix[k]]),2)) for k in K if n[ix[k]]>.05]); return K,n,C
if __name__=='__main__': analyse(*point(sys.argv[1],sys.argv[2]))
