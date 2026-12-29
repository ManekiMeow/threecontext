"""Search for a small symmetric certificate of 3.92(b): positive definite integer matrices M1 (psi, x+x', Yx+Zx', Zx+Yx') and M2 (x-x', Yx-Zx', Zx-Yx') with
<M1,G1>+<M2,G2> = K (8/45 |psi|^2 - |x|^2 - |x'|^2) on all Gram matrices that satisfy the relations and [Yx,Zx']=0."""
import numpy as np, cvxpy as cp, sys
from exact import *
def eqs():
    # rows: linear conditions on the 16 entries; returned as functions of (M1,M2)
    return [lambda A,B:2*A[1][2]+A[2][2]+2*B[0][1]+B[1][1],            # alpha=|Yx|^2+|Zx'|^2
            lambda A,B:2*A[1][3]+A[3][3]+2*B[0][2]+B[2][2],            # beta=|Zx|^2+|Yx'|^2
            lambda A,B:A[1][2]+A[1][3]+A[2][3]-B[0][1]-B[0][2]-B[1][2],# gamma=[Yx,Yx']+[Zx,Zx']  (halved)
            lambda A,B:A[3][3]-B[2][2]]                                 # delta=[Zx,Yx'] (halved)
def primal():
    c,a,b,g,d=[cp.Variable() for _ in range(5)]
    G1=cp.bmat([[1,c,c,c],[c,c,a+g,b+g],[c,a+g,a,g],[c,b+g,g,b+2*d]]); G2=cp.bmat([[c,a-g,b-g],[a-g,a,-g],[b-g,-g,b-2*d]])
    p=cp.Problem(cp.Maximize(c),[G1>>0,G2>>0]); p.solve(solver=cp.CLARABEL,tol_gap_abs=1e-12,tol_gap_rel=1e-12,tol_feas=1e-12); return p.value,[float(v.value) for v in (a,b,g,d)]
if __name__=='__main__':
    v,w=primal(); print('maximum of p+p\' over the relations: %.10f'%v,' 8/45 = %.10f'%(8/45),'  alpha,beta,gamma,delta',w)
    A=cp.Variable((4,4),symmetric=True); B=cp.Variable((3,3),symmetric=True); t=cp.Variable()
    con=[f(A,B)==0 for f in eqs()]+[A[0,0]==8/45,2*(A[0,1]+A[0,2]+A[0,3])+A[1,1]+B[0,0]==-1]
    pr=cp.Problem(cp.Maximize(t),con+[A>>t*np.eye(4),B>>t*np.eye(3)]); pr.solve(solver=cp.CLARABEL); print('largest smallest eigenvalue',pr.value); print(np.round(A.value,5)); print(np.round(B.value,5))
    pr=cp.Problem(cp.Maximize(cp.log_det(A)+cp.log_det(B)),con); pr.solve(solver=cp.CLARABEL); print('analytic centre'); print(np.round(A.value,5)); print(np.round(B.value,5)); np.savez('path_center.npz',A=A.value,B=B.value)
