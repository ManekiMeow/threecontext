"""Bounds for every variable that follow from the rows of the model alone: interval propagation through equations, inequalities, diagonals, and |x_ij|^2 <= x_ii x_jj for the off-diagonal Gram entries. Start: frequencies of pair types between 0 and 1.
usage: ub.py MODEL [KEEP.txt]"""
import sys; from red import *; from zeros import allowed
def interval(m,zero=None,rounds=60,verbose=False):
    okE,okP,okB=allowed(m); n=m.n; lo,hi=np.full(n,-np.inf),np.full(n,np.inf); lo[0]=hi[0]=1; T=np.array(list(m.types)); lo[T]=0; hi[T]=1
    if zero is not None: lo[zero]=hi[zero]=0
    dg=np.flatnonzero(m.diag&okB); off=np.flatnonzero(~m.diag&okB); D=m.B[dg].tocsr(); O=m.B[off].tocsr(); E=m.E[np.flatnonzero(okE)]; Q=sparse.vstack([m.P[np.flatnonzero(okP)],D,E,-E]).tocsr(); Q.eliminate_zeros(); O.eliminate_zeros(); nd=(m.P[np.flatnonzero(okP)]).shape[0]
    dkey={(int(b),int(i)):k for k,(b,i) in enumerate(zip(m.blk[dg],m.bi[dg]))}; o1=np.array([dkey[int(b),int(i)] for b,i in zip(m.blk[off],m.bi[off])]); o2=np.array([dkey[int(b),int(i)] for b,i in zip(m.blk[off],m.bj[off])])
    R=np.repeat(np.arange(Q.shape[0]),np.diff(Q.indptr)); J,C=Q.indices,Q.data; Ro=np.repeat(np.arange(O.shape[0]),np.diff(O.indptr)); Jo,Co=O.indices,O.data
    def tighten(R,J,C,nr,low):       # sum C x >= low (row wise)  =>  bound for every variable
        nonlocal lo,hi
        t=np.where(C>0,C*hi[J],C*lo[J]); inf=~np.isfinite(t); k=np.bincount(R,weights=inf,minlength=nr); f=np.bincount(R,weights=np.where(inf,0,t),minlength=nr)   # upper bound of the row
        rest=np.where(inf,np.where(k[R]==1,f[R],np.inf),np.where(k[R]==0,f[R]-t,np.inf))   # upper bound of the other terms
        b=(low[R]-rest)/C; ok=np.isfinite(b); up=ok&(C<0); dn=ok&(C>0); nh=hi.copy(); np.minimum.at(nh,J[up],b[up]); nl=lo.copy(); np.maximum.at(nl,J[dn],b[dn]); hi=np.minimum(hi,nh+1e-12*(1+abs(nh))*(nh!=0)) ; lo=np.maximum(lo,nl-1e-12*(1+abs(nl))*(nl!=0))
    for it in range(rounds):
        a=np.isfinite(hi).sum()+np.isfinite(lo).sum(); s=np.where(np.isfinite(hi),hi,0).sum()
        tighten(R,J,C,Q.shape[0],np.zeros(Q.shape[0]))
        t=np.where(D.data>0,D.data*hi[D.indices],D.data*lo[D.indices]); d=np.bincount(np.repeat(np.arange(D.shape[0]),np.diff(D.indptr)),weights=np.where(np.isfinite(t),t,0),minlength=D.shape[0]); d[np.unique(np.repeat(np.arange(D.shape[0]),np.diff(D.indptr))[~np.isfinite(t)])]=np.inf; d=np.maximum(d,0)
        with np.errstate(invalid='ignore'): g=np.sqrt(d[o1]*d[o2])*(1+1e-12); 
        g=np.where((d[o1]==0)|(d[o2]==0),0,g); tighten(Ro,Jo,Co,O.shape[0],-g); tighten(Ro,Jo,-Co,O.shape[0],-g)
        a2=np.isfinite(hi).sum()+np.isfinite(lo).sum(); s2=np.where(np.isfinite(hi),hi,0).sum()
        if verbose: print(it,a2,'%.3f'%s2,flush=True)
        if a2==a and abs(s2-s)<1e-3*abs(s): break
    return lo,hi
if __name__=='__main__':
    t=time.time(); m=load(sys.argv[1]); z=None
    if len(sys.argv)>2: from zeros import vanish; z=vanish(m,{int(x) for x in open(sys.argv[2]).read().split()})[0]
    lo,hi=interval(m,z,verbose=True); b=np.maximum(abs(lo),abs(hi)); print('variables without bound',int((~np.isfinite(b)).sum()),'%.0fs'%(time.time()-t)); F=defaultdict(list)
    for k,i in m.ids.items():
        if i: F['type '+str(k[1]) if isinstance(k[0],tuple) else k[0] if k[0] not in('four','d19') else k[:2]].append((b[i],lo[i],hi[i],k))
    for q,L in sorted(F.items(),key=str): w=max(L,key=lambda x:x[0]); print(q,len(L),'largest bound %.3f [%.3f,%.3f]'%w[:3],w[3])
