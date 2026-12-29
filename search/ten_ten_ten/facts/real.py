"""Genuine realizations for numerical tests (contexts of other sizes, since none with three contexts of ten events is known).
A realization is stored as (ctx, F): lists of events of the three contexts and the Hermitian positive semidefinite matrix F of <f_i|f_j>.
h33()                 nine points of AG(2,3) and twice its twelve lines: <f_a|f_b> = 1/36 for a in b, 1/24 for distinct parallel lines b, c
blow(R, k)            every event is replaced by k copies with random shares (f = sum of k orthogonal parts), still triangle-free
sdp(ctx, E, obj)      realization with support inside the edge set E that maximizes a random linear functional (None if infeasible)"""
import numpy as np, itertools
def h33():
    pts=[(x,y) for x in range(3) for y in range(3)]; dirs=[(1,0),(0,1),(1,1),(1,2)]; lines=[]
    for d in dirs:
        seen=set()
        for p in pts:
            l=frozenset(((p[0]+t*d[0])%3,(p[1]+t*d[1])%3) for t in range(3))
            if l not in seen: seen.add(l); lines.append((d,l))
    n=33; F=np.zeros((n,n)); A=range(9); B=range(9,21); C=range(21,33)
    for i in A: F[i,i]=1/9
    for i in list(B)+list(C): F[i,i]=1/12
    L=lambda j:lines[(j-9)%12]
    for i in A:
        for j in list(B)+list(C):
            if pts[i] in L(j)[1]: F[i,j]=F[j,i]=1/36
    for b in B:
        for c in C:
            if L(b)[0]==L(c)[0] and L(b)[1]!=L(c)[1]: F[b,c]=F[c,b]=1/24
    return [list(A),list(B),list(C)],F
def check(R,tol=1e-7):
    ctx,F=R; w=np.linalg.eigvalsh(F); p=np.real(np.diag(F)); assert w[0]>-tol,w[0]
    for X in ctx:
        assert abs(F[:,X].sum(1)-p).max()<tol and abs(F[np.ix_(X,X)]-np.diag(p[X])).max()<tol
    S=np.abs(F)>10*tol; A,B,C=ctx; t=(S[np.ix_(A,B)].astype(int)@S[np.ix_(B,C)].astype(int))*S[np.ix_(A,C)]; assert t.sum()==0; return int((w>tol).sum())
def blow(R,k,rng):
    """k copies of every event: f_i -> parts s_a f_i + w_a, w_a orthogonal to everything else, sum s_a = 1"""
    ctx,F=R; n=len(F); s=rng.dirichlet(np.ones(k)*2,size=n); G=np.zeros((n*k,n*k),F.dtype)
    for i in range(n):
        for j in range(n):
            if i!=j: G[i*k:i*k+k,j*k:j*k+k]=F[i,j]*np.outer(s[i],s[j])
        G[i*k:i*k+k,i*k:i*k+k]=np.diag(s[i]*F[i,i].real)
    return [[i*k+a for i in X for a in range(k)] for X in ctx],G
def sdp(ctx,E,W=None,pmin=0,extra=None,cplx=False,solver='CLARABEL'):
    import cvxpy as cp
    n=sum(map(len,ctx)); F=cp.Variable((n,n),hermitian=True) if cplx else cp.Variable((n,n),symmetric=True); col={v:a for a,X in enumerate(ctx) for v in X}; con=[F>>0]; E={(min(e),max(e)) for e in E}
    Z=np.ones((n,n)); 
    for i in range(n): Z[i,i]=0
    for i,j in E: Z[i,j]=Z[j,i]=0
    con.append(cp.multiply(Z,F)==0); d=cp.real(cp.diag(F)) if cplx else cp.diag(F)
    for X in ctx:
        e=np.zeros(n); e[X]=1; con.append((F@e)==cp.diag(F)); con.append(e@d==1)
    if pmin: con.append(d>=pmin)
    if extra: con+=extra(F)
    ob=cp.Maximize(cp.sum(cp.multiply(W,cp.real(F) if cplx else F))) if W is not None else cp.Minimize(0); pr=cp.Problem(ob,con)
    try: pr.solve(solver=solver)
    except Exception: return None
    if pr.status not in('optimal','optimal_inaccurate'): return None
    return ctx,F.value
if __name__=='__main__':
    R=h33(); print('H33: dimension',check(R)); rng=np.random.default_rng(1); Q=blow(R,2,rng); print('66 events: dimension',check(Q),'smallest p',np.diag(Q[1]).min())
