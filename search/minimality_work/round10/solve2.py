import sys,pickle,time; from solve1 import *; from generate_projections import select_equations
def run(kind,E,label,iters=120,objective=None,verbose=False,extra=None,save=None):
    d=pickle.load(open(S+'single/'+kind+'.pkl','rb')); t=time.time()
    eq,pos,blocks,val,miss,bad,viol=reduce_system(d,E)
    # one-by-one blocks become inequalities
    pos+= [B[0][0] for B in blocks if len(B)==1]; blocks=[B for B in blocks if len(B)>1]
    if extra: extra(d,val,eq,pos,blocks)
    # keep independent equations (row reduction on the unknowns; the constant is checked for consistency)
    keep=select_equations([{(-1 if i==0 else i):c for i,c in r.items()} for r in eq]); eq=[eq[i] for i in keep]
    r,info,x=conic(eq,pos,blocks,iters,verbose); 
    print(label,kind,'vars',info['vars'],'eq',len(eq),'pos',len(pos),'blocks',len(blocks),'forbidden',len(miss),'violated',len(viol),'bad',bad,'| shift %.3e'%r.x[-1],r.status,'res %.0e %.0e'%(r.r_prim,r.r_dual),'it',r.iterations,'%.0fs'%(time.time()-t),flush=True)
    if save: pickle.dump((x,val,float(r.x[-1])),open(save,'wb'))
    return r,x,val
def conic(eq,pos,blocks,iters,verbose):
    ids=sorted({i for r in eq+pos for i in r if i}|{i for B in blocks for row in B for x in row for i in x if i}); ix={i:k for k,i in enumerate(ids)}; n=len(ids)+1; u=n-1
    I,J,V,b=[],[],[],[]; m=0; sc=lambda r:max(1.,max(map(abs,r.values()),default=0))
    def put(j,v): I.append(m);J.append(j);V.append(v)
    for r in eq:
        s=sc(r)
        for i,c in r.items():
            if i: put(ix[i],c/s)
        b.append(-r.get(0,0)/s); m+=1
    cones=[clarabel.ZeroConeT(m)]; m0=m
    for r in pos:
        s=sc(r)
        for i,c in r.items():
            if i: put(ix[i],-c/s)
        put(u,-1.); b.append(r.get(0,0)/s); m+=1
    cones.append(clarabel.NonnegativeConeT(m-m0))
    for B in blocks:
        q=len(B); w=max(sc(x) for row in B for x in row); s=max(1,int((w/32)**.5))**2
        for j in range(q):
            for i in range(j+1):
                h=1. if i==j else sqrt(2)
                for k,c in B[i][j].items():
                    if k: put(ix[k],-h*c/s)
                if i==j: put(u,-1./s)
                b.append(h*B[i][j].get(0,0)/s); m+=1
        cones.append(clarabel.PSDTriangleConeT(q))
    A=sparse.csc_matrix((V,(I,J)),shape=(m,n)); q=np.zeros(n); q[u]=5
    st=clarabel.DefaultSettings(); st.verbose=verbose; st.max_threads=1
    for k,v in dict(direct_solve_method='faer',static_regularization_constant=1e-8,dynamic_regularization_delta=2e-7,iterative_refinement_stop_ratio=1.1,iterative_refinement_max_iter=25,tol_gap_abs=1e-10,tol_feas=1e-10,max_step_fraction=.96,max_iter=iters).items(): setattr(st,k,v)
    t=time.time(); r=clarabel.DefaultSolver(sparse.csc_matrix((n,n)),q,A,np.array(b),cones,st).solve(); return r,dict(vars=n,time=time.time()-t),{i:r.x[k] for i,k in ix.items()}
if __name__=='__main__': run(sys.argv[1],maximal(load(S+sys.argv[2])),sys.argv[2],verbose=len(sys.argv)>3,save=S+'single/last_'+sys.argv[1]+'.pkl')
