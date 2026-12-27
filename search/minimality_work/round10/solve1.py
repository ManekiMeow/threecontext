import sys,pickle,time; from single import *; import numpy as np, clarabel; from scipy import sparse; from math import sqrt
def reduce_system(d,E,drop=None):
    """Substitute the graph's frequencies. Returns rows on remaining variables; index 0 = constant."""
    P=d['pairs']; f=frequencies(E); val={}; miss=[]
    for k,x in f.items():
        r=P.get(k,({},))[0]
        if not r: miss.append(k); continue
        (i,c),=r.items(); val[i]=float(x)/c
    inv={i:k for k,i in d['ids'].items()}
    prof=lambda key:isinstance(key[0],tuple) and len(key[0])==3 and isinstance(key[0][0],tuple)
    present={inv[i][0] for i in val if prof(inv[i])}
    for k,i in d['ids'].items():
        if prof(k) and k[0] not in present: val[i]=0.
    val.pop(0,None)
    def sub(row):
        o={}; 
        for i,c in row.items():
            if not c: continue
            if i in val:
                if val[i]: o[0]=o.get(0,0)+c*val[i]
            else: o[i]=o.get(i,0)+c
        return {i:c for i,c in o.items() if abs(c)>1e-13}
    # equations with a single unknown fix further variables; iterate
    eq=[sub(r) for r in d['eq']]; changed=True; rounds=0; bad=0
    while changed and rounds<30:
        changed=False; rounds+=1; new=[]
        for r in eq:
            u=[i for i in r if i]
            if len(u)==1: 
                v=-r.get(0,0)/r[u[0]]
                if u[0] in val and abs(val[u[0]]-v)>1e-9: bad+=1
                val[u[0]]=v if abs(v)>1e-14 else 0.; changed=True
            elif u: new.append(r)
            elif abs(r.get(0,0))>1e-9: bad+=1
        eq=[sub(r) for r in new]
    eq=[r for r in eq if any(i for i in r)]
    pos=[]; viol=[]
    for r in d['pos']:
        r=sub(r); u=[i for i in r if i]
        if u: pos.append(r)
        elif r.get(0,0)<-1e-9: viol.append(r[0])
    blocks=[]; seen=set()
    for b in d['blocks']:
        B=[[sub(x) for x in row] for row in b]; keep=[i for i in range(len(B)) if any(B[i][j] for j in range(len(B)))]
        if not keep: continue
        B=[[B[i][j] for j in keep] for i in keep]; key=str(B)
        if key in seen: continue
        seen.add(key); blocks.append(B)
    return eq,pos,blocks,val,miss,bad,viol
def solve(eq,pos,blocks,verbose=False,maxiter=150,shift=True):
    ids=sorted({i for r in eq+pos for i in r if i}|{i for B in blocks for row in B for x in row for i in x if i}); ix={i:k for k,i in enumerate(ids)}; n=len(ids)+1; u=n-1
    I,J,V,b=[],[],[],[]; m=0; cones=[]
    sc=lambda r:max(1.,max(map(abs,r.values()),default=0))
    # drop dependent equations by QR on a dense/sparse copy is left to the solver's regularization
    for r in eq:
        s=sc(r)
        for i,c in r.items():
            if i: I.append(m);J.append(ix[i]);V.append(c/s)
        b.append(-r.get(0,0)/s); m+=1
    cones.append(clarabel.ZeroConeT(m)); m0=m
    for r in pos:
        s=sc(r)
        for i,c in r.items():
            if i: I.append(m);J.append(ix[i]);V.append(-c/s)
        if shift: I.append(m);J.append(u);V.append(-1.)
        b.append(r.get(0,0)/s); m+=1
    if m>m0: cones.append(clarabel.NonnegativeConeT(m-m0))
    for B in blocks:
        q=len(B); s=max(1.,max(sc(x) for row in B for x in row)/32)
        for j in range(q):
            for i in range(j+1):
                w=1. if i==j else sqrt(2)
                for k,c in B[i][j].items():
                    if k: I.append(m);J.append(ix[k]);V.append(-w*c/s)
                if i==j and shift: I.append(m);J.append(u);V.append(-1.)
                b.append(w*B[i][j].get(0,0)/s); m+=1
        cones.append(clarabel.PSDTriangleConeT(q))
    A=sparse.csc_matrix((V,(I,J)),shape=(m,n)); q=np.zeros(n); q[u]=1
    st=clarabel.DefaultSettings(); st.verbose=verbose; st.max_threads=1; st.max_iter=maxiter; st.direct_solve_method='faer'; st.chordal_decomposition_enable=False; st.tol_gap_abs=st.tol_feas=1e-9
    if not shift: q[u]=0; A=sparse.vstack([A,sparse.csc_matrix(([1.],([0],[u])),shape=(1,n))]).tocsc(); b.append(0.); cones.append(clarabel.ZeroConeT(1))
    t=time.time(); r=clarabel.DefaultSolver(sparse.csc_matrix((n,n)),q,A,np.array(b),cones,st).solve(); return r,dict(vars=n,rows=m,blocks=len(blocks),time=time.time()-t),{i:r.x[k] for i,k in ix.items()}
if __name__=='__main__':
    kind,name=sys.argv[1:3]; d=pickle.load(open(kind+'.pkl','rb')); E=maximal(load(S+name)); t=time.time()
    eq,pos,blocks,val,miss,bad,viol=reduce_system(d,E); print(kind,name,'reduced: eq',len(eq),'pos',len(pos),'blocks',len(blocks),'largest',max(map(len,blocks)),'forbidden profiles',len(miss),'inconsistent equations',bad,'violated constants',len(viol),viol[:3],round(time.time()-t),'s',flush=True)
    r,info,x=solve(eq,pos,blocks); print('   ',info,'minimal shift %.3e'%r.x[-1],r.status,'residuals %.1e %.1e'%(r.r_prim,r.r_dual),'iterations',r.iterations,flush=True)
