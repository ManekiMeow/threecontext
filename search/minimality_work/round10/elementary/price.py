"""Local pricing of the inactive pair types. usage: price.py MODEL SOL.npz OUT.npz [PROCS]   For every type: minimum of the reduced cost over its own constraints at frequency one, with the multipliers."""
import sys; from red import *; from multiprocessing import Pool
def local(m):
    """rows whose variables all belong to one type"""
    def ends(A):
        o=m.own[A.indices]; n=np.diff(A.indptr); lo=np.full(A.shape[0],10**9); hi=np.full(A.shape[0],-1); g=n>0; st=A.indptr[:-1][g]; lo[g]=np.minimum.reduceat(o,st); hi[g]=np.maximum.reduceat(o,st); return lo,hi
    out={}; 
    for n,A in (('E',m.E),('P',m.P)):
        lo,hi=ends(A); g=np.flatnonzero((lo==hi)&(lo>=0)); D=defaultdict(list)
        for i in g: D[int(lo[i])].append(int(i))
        out[n]=D
    lo,hi=ends(m.B); lo=np.minimum.reduceat(lo,m.off[:-1]); hi=np.maximum.reduceat(hi,m.off[:-1]); D=defaultdict(list)
    for b in np.flatnonzero((lo==hi)&(lo>=0)): D[int(lo[b])].append(int(b))
    out['B']=D; return out
def solve(t):
    m,L,r=G; V=np.flatnonzero(m.own==t); ix={int(v):i for i,v in enumerate(V)}; n=len(V); c=r[V]; sub=lambda A,q:A[q][:,V]
    if not np.any(c): return t,0.,[],[],[]
    e=L['E'].get(t,[]); p=L['P'].get(t,[]); bs=L['B'].get(t,[]); one=np.zeros(n); one[ix[t]]=1; mats=[sparse.csr_matrix(one),sub(m.E,e),-sub(m.P,p),sparse.identity(n),-sparse.identity(n)]; rhs=[1.]+[0.]*len(e)+[0.]*len(p)+[10.]*(2*n); cones=[clarabel.ZeroConeT(1+len(e)),clarabel.NonnegativeConeT(len(p)+2*n)]; q=[]
    for b in bs: i=np.arange(m.off[b],m.off[b+1]); q.append(i); cones.append(clarabel.PSDTriangleConeT(int(m.sizes[b])))
    if q: q=np.concatenate(q); h=np.where(m.diag[q],1.,2**.5); mats.append(-sparse.diags(h)@sub(m.B,q)); rhs+=[0.]*len(q)
    A=sparse.vstack(mats).tocsc(); s=clarabel.DefaultSettings(); s.verbose=False; s.max_threads=1; k=abs(c).max(); res=clarabel.DefaultSolver(sparse.csc_matrix((n,n)),c/k,A,np.array(rhs),cones,s).solve(); z=np.array(res.z)*k; o=1+len(e)
    return t,res.obj_val*k,z[1:o],z[o:o+len(p)],(z[o+len(p)+2*n:]/np.where(m.diag[q],1.,2**.5) if len(q) else [])
if __name__=='__main__':
    t0=time.time(); name,sol,out=sys.argv[1:4]; procs=int(sys.argv[4]) if len(sys.argv)>4 else 1; m=load(name); d=np.load(sol); r=leftover(m,d['ye'],d['yp'],d['yb']); L=local(m); G=(m,L,r); act=set(d['act'].tolist()); todo=[t for t in m.types if t not in act]
    with Pool(procs) as P: R=P.map(solve,todo,chunksize=40)
    ye,yp,yb=d['ye'].copy(),d['yp'].copy(),d['yb'].copy(); val={}
    for t,v,a,b,c in R:
        val[t]=v
        if len(a): ye[L['E'][t]]+=a
        if len(b): yp[L['P'][t]]+=b
        if len(c): yb[np.concatenate([np.arange(m.off[b0],m.off[b0+1]) for b0 in L['B'][t]])]+=c
    c0=abs(r[0]); ts=sorted(val,key=val.get); vv=np.array([val[t] for t in ts])/c0; print('constant %.3e, types priced %d, negative beyond 0.01 / 0.1 / 1 / 10 of the constant:'%(r[0],len(ts)),[int((vv<-a).sum()) for a in (.01,.1,1,10)],'%.0fs'%(time.time()-t0)); np.savez(out,ye=ye,yp=yp,yb=yb,x=d['x'],act=d['act'],types=np.array(ts),val=vv)
    from collections import Counter; bad=[t for t,v in zip(ts,vv) if v<-.1]; print('kinds',Counter(('same','cross','edge')[t[0][0][1]+bool(t[0][1])] for t in (m.types[x] for x in bad)))
    for t,v in list(zip(ts,vv))[:12]: k=m.types[t]; print('%9.2f'%v,('same','cross','edge')[k[0][0][1]+bool(k[0][1])],k[1],k[2],k[0][2])
    o=(m.own<0); o[0]=False; w=np.flatnonzero(o&(abs(r)>.01*c0)); print('shared variables with leftover',len(w),Counter(str(k[:2]) for k,i in m.ids.items() if i in set(w.tolist())).most_common(8))
