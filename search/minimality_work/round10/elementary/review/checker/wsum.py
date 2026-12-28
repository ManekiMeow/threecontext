"""Exact weighted sum of the stored rows with the multipliers of a certificate (own code; integers only).
   total = sum_i y_i E_i + sum_i q_i I_i + sum_b <L_b L_b^T, G_b>     returns {variable: integer}"""
import json,gzip,time,sys,os
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__))+'/'; ELEM='/home/user/threecontext/search/minimality_work/round10/elementary/'
def load():
    d=np.load(HERE+'model.npz'); return {k:d[k] for k in d.files},json.load(open(HERE+'model.json'))
def certificate(case,path=None): return json.loads(gzip.decompress(open(path or ELEM+f'cert_{case}.json.gz','rb').read()))
B=18; MASK=(1<<B)-1
def gram(L,n):
    """L: list of rows of a lower triangular integer matrix. Returns a function (a,b)->(L L^T)[a,b] as Python int, exact."""
    big=max((abs(x) for r in L for x in r),default=0)
    if big>=1<<62: return lambda a,b:sum(x*y for x,y in zip(L[a],L[b]))
    M=np.zeros((n,n),np.int64)
    for a,r in enumerate(L): M[a,:len(r)]=r
    limbs=[]; rest=M
    while True:                                  # M = sum_k limbs[k] 2^(B k), limbs[k] in [0,2^B) except the last one, which is signed and small
        if abs(rest).max(initial=0)<=MASK: limbs.append(rest); break
        limbs.append(rest&MASK); rest=rest>>B
    k=len(limbs); assert n<<(2*B)<1<<62; prod=[np.zeros((n,n),np.int64) for _ in range(2*k-1)]; assert k*(n<<(2*B))<1<<62
    for i in range(k):
        for j in range(k): prod[i+j]+=limbs[i]@limbs[j].T
    return lambda a,b:sum(int(p[a,b])<<(B*h) for h,p in enumerate(prod))
def wsum(m,cert,allow=None,parts=('equalities','nonnegative','factors')):
    """allow: predicate (kind,row index) that must hold for every row used"""
    res={}
    for name,kind in (('equalities','E'),('nonnegative','I')):
        if name not in parts: continue
        P,J,V=(m[kind+x] for x in ('_p','_j','_v')); N=len(P)-1
        for i,y in cert[name].items():
            assert type(y) is int and (kind=='E' or y>=0); k=int(i); assert 0<=k<N and str(k)==i; assert allow is None or allow(kind,k),('refused row',kind,k)
            for j,v in zip(J[P[k]:P[k+1]].tolist(),V[P[k]:P[k+1]].tolist()): res[j]=res.get(j,0)+y*v
    if 'factors' in parts:
        P,J,V,F,S=(m['G'+x] for x in ('_p','_j','_v','_first','_size')); N=len(S)
        for i,L in cert['factors'].items():
            k=int(i); assert 0<=k<N and str(k)==i; assert allow is None or allow('G',k),('refused block',k); n=int(S[k]); assert len(L)==n and all(len(r)==a+1 and all(type(x) is int for x in r) for a,r in enumerate(L)); Z=gram(L,n); e=int(F[k]); p=P[e:e+n*(n+1)//2+1].tolist(); lo=p[0]; Jk,Vk=J[lo:p[-1]].tolist(),V[lo:p[-1]].tolist(); h=0
            for a in range(n):
                for b in range(a+1):
                    s,t=p[h]-lo,p[h+1]-lo; h+=1
                    if s==t: continue
                    z=Z(a,b)*(1 if a==b else 2)
                    if z:
                        for q in range(s,t): j=Jk[q]; res[j]=res.get(j,0)+z*Vk[q]
    return {j:v for j,v in res.items() if v}
if __name__=='__main__':
    import pickle; t=time.time(); m,lines=load(); print('model loaded %.1fs'%(time.time()-t),flush=True)
    for case in sys.argv[1:]:
        c=certificate(case); print(case,'certificate read %.0fs'%(time.time()-t),flush=True); r=wsum(m,c); print('nonzero coefficients',len(r),'constant',r.get(0),'%.0fs'%(time.time()-t),flush=True); pickle.dump(r,open(HERE+f'res_{case}.pkl','wb'))
        if 'counting' in c: print('counting part',wsum(m,c['counting'],parts=('equalities','nonnegative')))
