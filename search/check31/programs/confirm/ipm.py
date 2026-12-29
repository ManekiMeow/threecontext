"""Own barrier solver: x = x0 + N y solves the equations; blocks S_b = Q^T M(x) Q - t I (>0). maximize t, or a linear form at fixed t."""
import numpy as np
from scipy.linalg import null_space
import sys; sys.path.insert(0,'.')
from lib import *
def line(c,E):
    """maximize c a + sum log(1+a e) for a>0"""
    e=np.concatenate(E); lo=0.0; m=-e.min(); hi=(1/m)*(1-1e-9) if m>0 else 1e6
    for _ in range(60):
        a=(lo+hi)/2; d=c+(e/(1+a*e)).sum()
        if d>0: lo=a
        else: hi=a
    return max(lo*0.999,1e-12)
class Red:
    def __init__(s,P,blocks):
        """P: Prob with equations (variable 0 = t is ignored), blocks: list of (Q,terms)"""
        nv=P.nv; A=np.zeros((len(P.eqA)+1,nv)); b=np.zeros(len(P.eqA)+1)
        for r,(row,v) in enumerate(zip(P.eqA,P.eqb)):
            for k,c in row.items(): A[r,k]=c
            b[r]=v
        A[-1,0]=1.0
        U,sv,Vt=np.linalg.svd(A); rk=(sv>1e-9).sum(); s.N=Vt[rk:].T; s.x0=Vt[:rk].T@((U[:,:rk].T@b)/sv[:rk])
        s.res=np.abs(A@s.x0-b).max(); s.C=[];s.D=[]
        for Q,terms in blocks:
            m=Q.shape[1]; T=np.zeros((nv,m*m))
            for k,ent in terms:
                M=np.zeros((m,m))
                for i,j,c in ent:
                    if i==j: M+=c*np.outer(Q[i],Q[i])
                    else:
                        o=np.outer(Q[i],Q[j]); M+=c*(o+o.T)
                T[k]+=M.ravel()
            s.C.append((s.x0@T).reshape(m,m)); s.D.append((s.N.T@T).reshape(-1,m,m))
    def x(s,y): return s.x0+s.N@y
    def blocks(s,y): return [C+np.tensordot(y,D,1) for C,D in zip(s.C,s.D)]
    def margin(s,tol=1e-7,y=None,stop_above=None,maxit=200):
        ny=s.N.shape[1]; y=np.zeros(ny) if y is None else y.copy(); B=s.blocks(y)
        t=min(np.linalg.eigvalsh(b)[0] for b in B)-0.05; dim=sum(b.shape[0] for b in B); mu=0.05
        its=0
        while True:
            for inner in range(30):
                its+=1; g=np.zeros(ny+1); H=np.zeros((ny+1,ny+1)); g[-1]=1/mu; Ls=[]
                for b,D in zip(B,s.D):
                    m=b.shape[0]; L=np.linalg.cholesky(b-t*np.eye(m)); Ls.append(L); Li=np.linalg.inv(L)
                    W=(Li@D@Li.T).reshape(ny,-1); e=(-Li@Li.T).reshape(1,-1); W=np.vstack([W,e]); H+=W@W.T
                    g+=W[:,::m+1].sum(1)
                dz=np.linalg.solve(H+1e-13*np.eye(ny+1)*np.trace(H)/(ny+1),g); lam=np.sqrt(max(g@dz,0))
                a=line(dz[-1]/mu,[np.linalg.eigvalsh(np.linalg.solve(L0,np.linalg.solve(L0,np.tensordot(dz[:-1],D,1)-dz[-1]*np.eye(D.shape[1])).T)) for L0,D in zip(Ls,s.D)]) if lam>0.25 else 1.0
                y+=a*dz[:-1]; t+=a*dz[-1]; B=s.blocks(y)
                if lam<0.3: break
            if stop_above is not None and t>stop_above: return t,t+mu*dim,y,its
            if t+mu*dim*1.1< (stop_above if stop_above is not None else -1e9)-1: return t,t+mu*dim,y,its
            if mu*dim<tol or its>maxit: return t,t+mu*dim,y,its   # lower value and (approx) upper bound
            mu*=0.08
    def maximize(s,obj,y,t0,tol=1e-7,maxit=300):
        """maximize obj.x subject to blocks >= t0 (t0 < margin); y strictly feasible"""
        c=s.N.T@obj; ny=len(c); B=s.blocks(y); dim=sum(b.shape[0] for b in B); mu=0.02; its=0
        while True:
            for inner in range(40):
                its+=1; g=c/mu; H=np.zeros((ny,ny)); Ls=[]
                for b,D in zip(B,s.D):
                    m=b.shape[0]; L=np.linalg.cholesky(b-t0*np.eye(m)); Ls.append(L); Li=np.linalg.inv(L); W=(Li@D@Li.T).reshape(ny,-1); H+=W@W.T; g=g+W[:,::m+1].sum(1)
                dz=np.linalg.solve(H+1e-13*np.eye(ny)*np.trace(H)/ny,g); lam=np.sqrt(max(g@dz,0))
                a=line(c@dz/mu,[np.linalg.eigvalsh(np.linalg.solve(L0,np.linalg.solve(L0,np.tensordot(dz,D,1)).T)) for L0,D in zip(Ls,s.D)]) if lam>0.25 else 1.0
                y=y+a*dz; B=s.blocks(y)
                if lam<0.3: break
            v=obj@s.x(y)
            if mu*dim<tol or its>maxit: return v,v+mu*dim,y,its
            mu*=0.1
def two_red(H,free_rows=()):
    P=two_problem(H,free_rows); Q1,tO,Q2,tKO=P.parts; R=Red(P,[(Q1,tO),(Q2,tKO)]); R.P=P; return R
def full_red(sizes,adj):
    P=full_problem(sizes,adj); R=Red(P,[(P.Q,P.terms)]); R.P=P; return R
