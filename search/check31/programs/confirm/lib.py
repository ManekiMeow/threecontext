"""Exact semidefinite description of realizations with a given graph.
K = Gram matrix of the weighted events f_i. For a graph E containing the support, realizations (real or complex; Re K is again
a realization with the same p) are exactly the PSD matrices K with K_ii = p_i, K_ij = 0 for non-neighbours and for two events of
one context, sum over every other context of K_ij = p_i, and sum of p over a context = 1.
margin t* = largest t with K >= t on the complement of the forced kernel; t* < 0 means: no realization."""
import numpy as np, scipy.sparse as sp, clarabel
SQ=np.sqrt(2.0); METHOD='qdldl'
def comp(vectors):
    V=np.array(vectors,float).T
    U,s,_=np.linalg.svd(V,full_matrices=True)
    return U[:,len(vectors):]
def svec_idx(n):
    I=[(i,j) for j in range(n) for i in range(j+1)]
    return np.array([a for a,b in I]),np.array([b for a,b in I])
class Prob:
    def __init__(s,nv): s.nv=nv; s.eqA=[]; s.eqb=[]; s.inA=[]; s.inb=[]; s.psd=[]
    def eq(s,row,b): s.eqA.append(row); s.eqb.append(b)       # sum row = b
    def ge(s,row,b): s.inA.append(row); s.inb.append(b)       # sum row >= b
    def lmi(s,Q,terms,const=None):                            # sum_k x_k Q^T M_k Q + const >= 0 ; terms: list of (var, list of (i,j,coef)) symmetric entries
        s.psd.append((Q,terms,const))
    def solve(s,obj,verbose=False,eps=1e-9,maxit=80):
        """maximize obj (dict)"""
        q=np.zeros(s.nv)
        for k,v in obj.items(): q[k]-=v
        R=[];C=[];V=[];b=[];cones=[];r=0
        for row,rhs in zip(s.eqA,s.eqb):
            for k,v in row.items(): R.append(r);C.append(k);V.append(v)
            b.append(rhs); r+=1
        if s.eqA: cones.append(clarabel.ZeroConeT(len(s.eqA)))
        for row,rhs in zip(s.inA,s.inb):
            for k,v in row.items(): R.append(r);C.append(k);V.append(-v)
            b.append(-rhs); r+=1
        if s.inA: cones.append(clarabel.NonnegativeConeT(len(s.inA)))
        blocks=[sp.csc_matrix((V,(R,C)),shape=(r,s.nv))] if r else []
        b=list(b)
        for Q,terms,const in s.psd:
            m=Q.shape[1]; I,J=svec_idx(m); sc=np.where(I==J,1.0,SQ)
            cols=[];vals=[];rows=[]
            for k,ent in terms:
                M=np.zeros((m,m))
                for (i,j,c) in ent:
                    if i==j: M+=c*np.outer(Q[i],Q[i])
                    else:
                        o=np.outer(Q[i],Q[j]); M+=c*(o+o.T)
                v=-(M[I,J]*sc); nz=np.nonzero(np.abs(v)>1e-15)[0]
                rows.append(nz);cols.append(np.full(len(nz),k));vals.append(v[nz])
            A=sp.csc_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(len(I),s.nv))
            blocks.append(A); b.extend((const[I,J]*sc) if const is not None else np.zeros(len(I)))
            cones.append(clarabel.PSDTriangleConeT(m))
        A=sp.csc_matrix(sp.vstack(blocks,format='csc')); A.sum_duplicates(); A.sort_indices()
        st=clarabel.DefaultSettings(); st.verbose=verbose; st.max_iter=maxit; st.tol_gap_abs=eps; st.tol_gap_rel=eps; st.tol_feas=eps; st.direct_solve_method=METHOD
        sol=clarabel.DefaultSolver(sp.csc_matrix((s.nv,s.nv)),q,A,np.array(b),cones,st).solve()
        return str(sol.status),-sol.obj_val,np.array(sol.x),np.array(sol.z)
def full_problem(sizes,adj):
    """adj: n x n boolean, contexts consecutive. variables: 0=t, 1..n p, then edges"""
    n=sum(sizes); ctx=np.repeat(range(3),sizes); E=[(i,j) for i in range(n) for j in range(i+1,n) if adj[i,j]]
    P=Prob(1+n+len(E)); idx={e:1+n+k for k,e in enumerate(E)}
    for i in range(n):
        for y in range(3):
            if y==ctx[i]: continue
            row={1+i:-1.0}
            for j in range(n):
                if ctx[j]==y and adj[i,j]: row[idx[min(i,j),max(i,j)]]=1.0
            P.eq(row,0.0)
    P.eq({1+i:1.0 for i in range(sizes[0])},1.0)
    one=[(ctx==y).astype(float) for y in range(3)]
    Q=comp([one[0]-one[1],one[1]-one[2]])
    terms=[(1+i,[(i,i,1.0)]) for i in range(n)]+[(idx[e],[(e[0],e[1],1.0)]) for e in E]
    P.Q=Q; P.terms=terms; P.idx=idx; P.E=E; P.n=n; P.ctx=ctx
    return P
def margin(sizes,adj,**kw):
    P=full_problem(sizes,adj); n=P.n; m=P.Q.shape[1]
    # t enters as -t*I on the complement
    terms=P.terms+[(0,[(i,i,-1.0) for i in range(n)])]
    P.lmi(P.Q,terms); return P.solve({0:1.0},**kw)
def optimum(sizes,adj,obj,extra=None,**kw):
    """maximize sum obj[i] p_i over realizations (t fixed 0)"""
    P=full_problem(sizes,adj); P.lmi(P.Q,P.terms); P.eq({0:1.0},0.0)
    if extra: extra(P)
    return P.solve(obj,**kw)
def two_problem(H,free_rows=(),free_cols=()):
    """Two contexts with bipartite graph H (a x b booleans) and an arbitrary third projection P (P psi = psi).
    K >= Om >= 0, Om = <Pf_i|Pf_j>; K=0 on non-edges, Om=0 on edges. free_rows: rows (merged rest) without graph conditions."""
    a,b=H.shape; n=a+b; var=[0]; ids={}
    def new(name): ids[name]=len(ids)+1; return ids[name]
    for i in range(n): new(('p',i))
    for i in range(a):
        for j in range(b):
            fr=i in free_rows or j in free_cols
            if H[i,j] or fr: new(('k',i,a+j))
            if (not H[i,j]) or fr: new(('o',i,a+j))
    for s,t in ((0,a),(a,n)):
        for i in range(s,t):
            for j in range(i,t): new(('o',i,j))
    P=Prob(len(ids)+1); g=lambda *x: ids.get(tuple(x))
    for i in range(n):
        other=range(a,n) if i<a else range(a); own=range(a) if i<a else range(a,n)
        row={g('p',i):-1.0}
        for j in other:
            k=g('k',min(i,j),max(i,j))
            if k: row[k]=1.0
        P.eq(row,0.0)
        for grp in (own,other):
            row={g('p',i):-1.0}
            for j in grp:
                k=g('o',min(i,j),max(i,j))
                if k: row[k]=1.0
            P.eq(row,0.0)
    P.eq({g('p',i):1.0 for i in range(a)},1.0)
    oa=np.r_[np.ones(a),np.zeros(b)]; ob=np.r_[np.zeros(a),np.ones(b)]
    Q1=comp([oa-ob]); Q2=comp([oa,ob])
    tO=[(k,[(nm[1],nm[2],1.0)]) for nm,k in ids.items() if nm[0]=='o']
    tK=[(k,[(nm[1],nm[1],1.0)]) if nm[0]=='p' else (k,[(nm[1],nm[2],1.0)]) for nm,k in ids.items() if nm[0] in 'pk']
    tKO=tK+[(k,[(nm[1],nm[2],-1.0)]) for nm,k in ids.items() if nm[0]=='o']
    P.ids=ids; P.a=a; P.b=b; P.parts=(Q1,tO,Q2,tKO)
    return P
def two_margin(H,free_rows=(),**kw):
    P=two_problem(H,free_rows); Q1,tO,Q2,tKO=P.parts; n=P.a+P.b; I=[(i,i,-1.0) for i in range(n)]
    P.lmi(Q1,tO+[(0,I)]); P.lmi(Q2,tKO+[(0,I)]); r=P.solve({0:1.0},**kw); return r+(P,)
def two_opt(H,obj,free_rows=(),extra=None,**kw):
    P=two_problem(H,free_rows); Q1,tO,Q2,tKO=P.parts
    P.lmi(Q1,tO); P.lmi(Q2,tKO); P.eq({0:1.0},0.0)
    if extra: extra(P)
    r=P.solve({P.ids[k]:v for k,v in obj.items()},**kw); return r+(P,)
