"""compare the exact zero propagation (frequencies only) with presolve (ownership map), on the stored matrices"""
import sys; from red import *
def allowed(m):
    """rows whose condition is verified (red.ALWAYS lists the others)"""
    f=lambda x:x.split(':')[0].replace('.py','') not in ALWAYS and x.replace('.py:apply','').replace('.py','') not in ALWAYS and x.replace('.py','') not in ALWAYS
    return np.array([f(x) for x in m.tags['eq']]),np.array([f(x) for x in m.tags['pos']]),np.repeat(np.array([f(x) for x in m.tags['blk']]),np.diff(m.off))
def clip(m,yb):
    out=yb.copy(); low=0
    for k in np.unique(m.sizes):
        bs=np.flatnonzero(m.sizes==k); idx=m.off[bs][:,None]+np.arange(k*(k+1)//2)[None]; iu=np.tril_indices(k); T=np.zeros((len(bs),k,k)); T[:,iu[0],iu[1]]=yb[idx]; T[:,iu[1],iu[0]]=yb[idx]; g=abs(T).max((1,2))>0
        if not g.any(): continue
        w,V=np.linalg.eigh(T[g]); low=min(low,w.min()); Y=(V*np.maximum(0,w)[:,None,:])@V.transpose(0,2,1); out[idx[g]]=Y[:,iu[0],iu[1]]
    return out,low
def vanish(m,keep):
    okE,okP,okB=allowed(m); zero=np.zeros(m.n,bool); zero[[t for t in m.types if t not in keep]]=True; zero[[i for k,i in m.ids.items() if k[:2]==('four','edge_comm') and m.own[i] not in keep]]=True;   # averages over the edges of one type
    E,P,B=m.E[np.flatnonzero(okE)],m.P[np.flatnonzero(okP)],m.B
    dg=np.flatnonzero(m.diag&okB); off=np.flatnonzero(~m.diag&okB); D=B[dg].tocsr(); O=B[off].tocsr(); Q=sparse.vstack([P,D]).tocsr(); nn=np.zeros(m.n,bool); nn[0]=True
    n=np.diff(Q.indptr); r=np.flatnonzero(n==1); j,v=Q.indices[Q.indptr[r]],Q.data[Q.indptr[r]]; nn[j[v>0]]=True; hid=(~nn).astype(float)
    dkey={(int(b),int(i)):k for k,(b,i) in enumerate(zip(m.blk[dg],m.bi[dg]))}; o1=np.array([dkey[int(b),int(i)] for b,i in zip(m.blk[off],m.bi[off])]); o2=np.array([dkey[int(b),int(i)] for b,i in zip(m.blk[off],m.bj[off])])
    sg=lambda A:((A>0).astype(float),(A<0).astype(float),abs(A).sign()); S=[sg(E),sg(Q),sg(O)]
    def kill(A,rows):
        X=A[rows]; j=np.unique(X.indices[X.data!=0]); zero[j]=True; assert not zero[0]
    it=0
    while True:
        old=zero.sum(); it+=1
        for t,A in ((0,E),(1,Q),(2,O)):
            k=(~zero).astype(float); p,q,a=[X@k for X in S[t]]; h=S[t][2]@(k*hid); one=(a==1)
            if t==0: go=one|((h==0)&(a>0)&((p==0)|(q==0)))
            elif t==1: go=(h==0)&(p==0)&(q>0)
            else: dead=(S[1][2][P.shape[0]:]@k)==0; go=(dead[o1]|dead[o2])&(one|((h==0)&(a>0)&((p==0)|(q==0))))
            r=np.flatnonzero(go)
            if len(r): kill(A,r)
        if zero.sum()==old: return zero,it
if __name__=='__main__':
    t=time.time(); m=load(sys.argv[1]); K=set(int(x) for x in open(sys.argv[2]).read().split()); a=presolve(m,list(K),allowed(m)[1]); print('presolve',a.sum(),'%.0fs'%(time.time()-t),flush=True); b,it=vanish(m,K); print('vanish',b.sum(),it,'passes %.0fs'%(time.time()-t)); from collections import Counter; f=lambda k:'type '+str(k[1]) if isinstance(k[0],tuple) else str(k[0]) if k[0] not in('four','d19') else str(k[:2])
    for n,q in (('only presolve',a&~b),('only vanish',b&~a)): print(n,int(q.sum()),Counter(f(k) for k,i in m.ids.items() if q[i]).most_common(20)); print([k for k,i in m.ids.items() if q[i]][:5])
