"""Reduced solves of an elementary model (elem.py) with column generation: only the active pair types are kept, the others are priced with small local problems.
usage: red.py MODEL ACTIVE.txt OUT THREADS [drop=mod,mod] [its=150]   ACTIVE.txt: representative variable ids of the active types; writes OUT.npz (multipliers) and OUT.act"""
import sys,os,time,pickle,resource; import numpy as np, clarabel; from scipy import sparse; from collections import defaultdict
H=os.environ.get('H33_WORK','.')+'/'; sys.path.insert(0,os.environ['DEGREE30'])
ALWAYS={f'coupled:{i}' for i in range(158,164)}|{'coupled:D:159','pencil:pencil:19','pencil:pencil:21','pencil:spectral:41','pencil:spectral:42','pencil:spectral:50','fastcancel:apply:58'}   # conditions that are not verified and not needed
class M: pass
def load(name):
    m=M(); a=np.load(H+name+'.npz'); d=pickle.load(open(H+name+'.pkl','rb')); m.ids,m.pairs,m.labels,m.tags=d['ids'],d['pairs'],d['labels'],d['tags']; m.n=len(m.ids)
    mat=lambda n:sparse.csr_matrix((a[n+'_v'],a[n+'_j'],a[n+'_p']),shape=(len(a[n+'_p'])-1,m.n)); m.E,m.P,m.B=mat('eq'),mat('pos'),mat('blk'); m.F=mat('base'); m.sizes=a['sizes']; sz=m.sizes*(m.sizes+1)//2; m.off=np.concatenate([[0],np.cumsum(sz)]); m.blk=np.repeat(np.arange(len(m.sizes)),sz)
    i=np.concatenate([np.concatenate([np.arange(j+1) for j in range(k)]) for k in m.sizes]); j=np.concatenate([np.repeat(np.arange(k),np.arange(1,k+1)) for k in m.sizes]); m.bi,m.bj=i,j; m.diag=i==j
    # owner: the pair type of every variable that belongs to a single type
    own=np.full(m.n,-1); deg={}; m.types={}
    for k,(r,d0,d1) in m.pairs.items():
        m.types.setdefault(r,(k,d0,d1))
        if k[1]: deg[tuple(sorted((d0,d1)))]=r
    rep={k:r for k,(r,_,_) in m.pairs.items()}
    for k,i in m.ids.items():
        if i==0: continue
        if isinstance(k[0],tuple): own[i]=rep[k[0]]
        elif k[0]=='energy': own[i]=rep[(0,1),((0,1),),k[1]]
        elif k[0]=='through': own[i]=rep[(0,k[1][0]),(),k[1][1]]
        elif k[0]=='four' and k[1] in('product','norm','mix','path_mix','path_norm'): own[i]=m.labels[k[2]]
        elif k[0]=='four' and k[1] in('edge4','marked_energy') or k[0]=='d19' and k[1] in('square','half_product'): own[i]=deg[k[2]]
        elif k[0]=='four' and k[1] in('edge2','edge_comm'): own[i]=deg[tuple(sorted(k[2:4]))]
    m.own=own; return m
def presolve(m,active,rows_ok):
    """variables that vanish when the other types have frequency zero"""
    zero=np.zeros(m.n,bool); act=np.zeros(m.n,bool); act[list(active)]=True; o=m.own>=0; zero[o]=~act[m.own[o]]; zero[0]=False
    E,P,B=m.E,m.P,m.B; nn=np.zeros(m.n,bool)
    def single(A): n=np.diff(A.indptr); r=np.flatnonzero(n==1); return A.indices[A.indptr[r]],A.data[A.indptr[r]]
    for A in (P,B[np.flatnonzero(m.diag)]): j,v=single(A.tocsr()); nn[j[v>0]]=True
    nn[0]=False; aE,aP,aB=abs(E),abs(P),abs(B); neg=P.copy(); neg.data=(neg.data<0)*1.; pos=P.copy(); pos.data=(pos.data>0)*1.
    posE=E.copy(); posE.data=(posE.data>0)*1.; negE=E.copy(); negE.data=(negE.data<0)*1.; free=(~nn).astype(float); hid=abs(E).sign()@sparse.diags(free)   # hid: variables without known sign (the constant included)
    while True:
        k=(~zero).astype(float); old=zero.sum()
        c=(aE.sign()@k); r=np.flatnonzero(c==1)      # one variable left in an equation
        for i in r:
            j=E.indices[E.indptr[i]:E.indptr[i+1]]; j=j[~zero[j]]
            if len(j)==1 and j[0]!=0: zero[j[0]]=True
        k=(~zero).astype(float)                       # equations with nonnegative variables and equal signs
        if posE is not None:
            a,b,h=posE@k,negE@k,hid@k; r=np.flatnonzero(((a==0)|(b==0))&(a+b>0)&(h==0))
            for i in r: j=E.indices[E.indptr[i]:E.indptr[i+1]]; zero[j[~zero[j]]]=True
        k=(~zero).astype(float); bad=np.flatnonzero((pos@k==0)&(neg@k>0)&rows_ok)       # -c.x >= 0 with x >= 0
        for i in bad:
            j=P.indices[P.indptr[i]:P.indptr[i+1]]; j=j[~zero[j]]
            if nn[j].all() and 0 not in j: zero[j]=True
        k=(~zero).astype(float); live=aB.sign()@k>0; dz=np.zeros(len(m.sizes)*0+1); D=np.flatnonzero(m.diag&~live); dead=set(zip(m.blk[D].tolist(),m.bi[D].tolist()))
        cand=np.flatnonzero(live&~m.diag)
        for q in cand:
            b=m.blk[q]
            if (b,m.bi[q]) in dead or (b,m.bj[q]) in dead:
                j=B.indices[B.indptr[q]:B.indptr[q+1]]; j=j[~zero[j]]
                if len(j)==1 and j[0]!=0: zero[j[0]]=True
        if zero.sum()==old: return zero
def independent(A,select):
    return select
def compress(F,mats):
    """write F-sums that occur in the rows as new variables: A = A' + C F for every matrix; returns F used, [A'], [C]"""
    R=sparse.vstack(mats).tocsr(); F=F.tocsr(); F.eliminate_zeros(); rows=[]; seen=set()
    for a in range(F.shape[0]):
        j,v=F.indices[F.indptr[a]:F.indptr[a+1]],F.data[F.indptr[a]:F.indptr[a+1]]
        if len(j)<6: continue
        o=np.argsort(j); j,v=j[o],v[o]; g=np.gcd.reduce(np.abs(v).astype(np.int64)); v=v/g*(1 if v[0]>0 else -1); k=(j.tobytes(),v.tobytes())
        if k not in seen: seen.add(k); rows.append((j,v))
    rows.sort(key=lambda t:-len(t[0])); ci,cj,cv=[],[],[]; use=[]
    for j,v in rows:
        X=(R[:,j]@sparse.diags(1/v)).tocsr(); X.eliminate_zeros(); c=np.diff(X.indptr); hit=np.flatnonzero(c>.6*len(j)); 
        if len(hit)<3: continue
        a=len(use); ri=[]; rc=[]
        for i in hit:
            x=X.data[X.indptr[i]:X.indptr[i+1]]; u,n=np.unique(x,return_counts=True); b=n.argmax()
            if 2*n[b]>len(j)+4+c[i]-n[b] and u[b]==round(u[b]): ri.append(i); rc.append(u[b])
        if len(ri)<3: continue
        use.append((j,v)); ci+=ri; cj+=[a]*len(ri); cv+=rc; R=(R-sparse.csr_matrix((rc,(ri,np.zeros(len(ri),int))),shape=(R.shape[0],1))@sparse.csr_matrix((v,(np.zeros(len(j),int),j)),shape=(1,R.shape[1]))).tocsr(); R.eliminate_zeros()
    nf=len(use); G=sparse.csr_matrix((np.concatenate([v for j,v in use]),(np.repeat(np.arange(nf),[len(j) for j,v in use]),np.concatenate([j for j,v in use]))),shape=(nf,R.shape[1])) if nf else sparse.csr_matrix((0,R.shape[1])); C=sparse.csr_matrix((cv,(ci,cj)),shape=(R.shape[0],nf)); o=np.cumsum([0]+[x.shape[0] for x in mats]); return G,[R[a:b] for a,b in zip(o[:-1],o[1:])],[C[a:b] for a,b in zip(o[:-1],o[1:])]
def master(m,active,threads,drop=(),its=150,verbose=False,agg=True,save=None):
    """min 5u, rows + u >= 0, blocks + u I >= 0 (rows and blocks scaled); returns multipliers of the original rows"""
    t=time.time(); drop=set(drop)|ALWAYS; ok=lambda n:np.array([x.split(':')[0].replace('.py','') not in drop and x.replace('.py:apply','').replace('.py','') not in drop and x.replace('.py','') not in drop for x in m.tags[n]]); okE,okP,okB=ok('eq'),ok('pos'),ok('blk')
    zero=presolve(m,active,okP); keep=np.flatnonzero(~zero); keep=keep[keep!=0]; K=sparse.csr_matrix((np.ones(len(keep)),(keep,np.arange(len(keep)))),shape=(m.n,len(keep))); n=len(keep)
    def sub(A): X=(A@K).tocsr(); X.eliminate_zeros(); return X,A[:,[0]].toarray().ravel()
    E,e0=sub(m.E); P,p0=sub(m.P); B,b0=sub(m.B); mx=lambda X,c:np.maximum(np.maximum(1,abs(X).max(axis=1).toarray().ravel()),abs(c))
    ne=np.flatnonzero((np.diff(E.indptr)>0)&okE)
    from generate_projections import select_equations
    sel=select_equations([{**dict(zip((E.indices[E.indptr[i]:E.indptr[i+1]]+1).tolist(),E.data[E.indptr[i]:E.indptr[i+1]].tolist())),**({0:e0[i]} if e0[i] else {})} for i in ne]); ne=ne[np.array(sorted(sel))]
    npz=np.flatnonzero(((np.diff(P.indptr)>0)|(p0!=0))&okP); se,sp=mx(E,e0)[ne],mx(P,p0)[npz]
    live=(np.diff(B.indptr)>0)|(b0!=0); cones=[clarabel.ZeroConeT(len(ne)),clarabel.NonnegativeConeT(len(npz))]; w=mx(B,b0); rowsB=[]; divs=[]; info=[]; psd=0
    for b in np.flatnonzero(okB):
        o,k=m.off[b],m.sizes[b]; idx=np.arange(o,m.off[b+1]); L=live[idx]; I,J=m.bi[idx],m.bj[idx]; use=np.unique(np.concatenate([I[L],J[L]]))
        if not len(use): continue
        mask=np.isin(I,use)&np.isin(J,use); q=idx[mask]; s=max(1,int((w[q].max()/32)**.5))**2; rowsB.append(q); divs.append(np.full(len(q),float(s))); info.append(len(use)); cones.append(clarabel.PSDTriangleConeT(len(use)))
    q=np.concatenate(rowsB); dv=np.concatenate(divs); h=np.where(m.diag[q],1.,2**.5)/dv; u=lambda x:sparse.csr_matrix(x.reshape(-1,1))
    G,(E1,P1,B1),(CE,CP,CB)=compress(m.F@K if agg else sparse.csr_matrix((0,n)),[E[ne],P[npz],B[q]]); nf=G.shape[0]; nn0=E[ne].nnz+P[npz].nnz+B[q].nnz; sg=mx(G,np.zeros(nf)) if nf else np.ones(0)
    A=sparse.vstack([sparse.hstack([sparse.diags(1/se)@E1,u(np.zeros(len(ne))),sparse.diags(1/se)@CE]),sparse.hstack([sparse.diags(1/sg)@G,u(np.zeros(nf)),-sparse.diags(1/sg)]),sparse.hstack([-sparse.diags(1/sp)@P1,u(-np.ones(len(npz))),-sparse.diags(1/sp)@CP]),sparse.hstack([-sparse.diags(h)@B1,u(-np.where(m.diag[q],1/dv,0)),-sparse.diags(h)@CB])]).tocsc()
    cones[0]=clarabel.ZeroConeT(len(ne)+nf); rhs=np.concatenate([-e0[ne]/se,np.zeros(nf),p0[npz]/sp,h*b0[q]]); c=np.zeros(n+1+nf); c[n]=5; print('nonzeros',nn0,'->',A.nnz,'with',nf,'sums','%.0fs'%(time.time()-t),flush=True); st=clarabel.DefaultSettings(); st.verbose=verbose; st.max_threads=threads
    for k,v in dict(direct_solve_method='faer',static_regularization_constant=1e-8,dynamic_regularization_delta=2e-7,iterative_refinement_stop_ratio=1.1,iterative_refinement_max_iter=25,tol_gap_abs=1e-10,tol_feas=1e-10,max_step_fraction=.96,max_iter=its).items(): setattr(st,k,v)
    print('active',len(active),'variables',n,'equations',len(ne),'inequalities',len(npz),'blocks',len(info),'largest',sorted(info,reverse=True)[:4],'%.0fs'%(time.time()-t),flush=True)
    if save: pickle.dump(dict(A=A,rhs=rhs,c=c,ncone=(len(ne)+nf,len(npz),info),n=n,nf=nf,ne=ne,npz=npz,q=q,dv=dv,se=se,sp=sp,keep=keep,zero=zero,act=np.array(active)),open(save,'wb'),protocol=4); return
    r=clarabel.DefaultSolver(sparse.csc_matrix((n+1+nf,n+1+nf)),c,A,rhs,cones,st).solve(); z=np.array(r.z); z=np.concatenate([z[:len(ne)],z[len(ne)+nf:]]); x=np.zeros(m.n); x[0]=1; x[keep]=np.array(r.x)[:n]
    ye=np.zeros(m.E.shape[0]); ye[ne]=-z[:len(ne)]/se; yp=np.zeros(m.P.shape[0]); yp[npz]=z[len(ne):len(ne)+len(npz)]/sp; yb=np.zeros(m.B.shape[0]); yb[q]=z[len(ne)+len(npz):]/np.where(m.diag[q],1.,2**.5)/dv
    print('shift %.3e %s res %.0e %.0e %d iterations %.0fs'%(r.x[n],r.status,r.r_prim,r.r_dual,r.iterations,time.time()-t),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB',flush=True); return r.x[n],ye,yp,yb,x,zero
def leftover(m,ye,yp,yb): return m.E.T@ye+m.P.T@yp+m.B.T@(yb*np.where(m.diag,1.,2.))
