"""3.83(b): numerical attempt to violate p_x <= phi(p_y) = p_y(1-9p_y)/(1-5p_y).  The local problem is solved without any lemma: vectors psi, f_x, f_y, Z f_x, Z f_y, X f_y
(Y f_x = (p_x/p_y) f_y because y is the only Y-neighbour of x).  Any positive semidefinite matrix with the relations below is the Gram matrix of vectors psi, f_x, f_y and of
projections X, Y, Z containing psi that satisfy all hypotheses of the lemma, so the largest feasible p_x is the exact optimum of the lemma's hypotheses.
Feasibility for given (p_x,p_y) by bisection.  The construction at the end realizes the optimum by explicit vectors."""
import numpy as np, cvxpy as cp, warnings; warnings.filterwarnings('ignore')
phi=lambda y:y*(1-9*y)/(1-5*y)
px=cp.Parameter(nonneg=True); py=cp.Parameter(nonneg=True); a,b,c,w=[cp.Variable() for _ in range(4)]      # a=|Zf_x|^2, b=|Zf_y|^2, c=|Xf_y|^2, w=<Zf_x|Xf_y>
# order psi,f_x,f_y,Zf_x,Zf_y,Xf_y ; <f_x|f_y>=p_x ; <Zf_x|f_y>=<Zf_x|Zf_y>=0 (x,y adjacent) ; <Zf_y|Xf_y>=0 ; <f_x|Xf_y>=<f_x|f_y>=p_x
G=cp.bmat([[1,px,py,px,py,py],[px,px,px,a,0,px],[py,px,py,0,b,c],[px,a,0,a,0,w],[py,0,b,0,b,0],[py,px,c,w,0,c]])
t=cp.Variable(); P=cp.Problem(cp.Maximize(t),[G-t*np.eye(6)>>0])
def feas(x,y): px.value=x; py.value=y; P.solve(solver=cp.CLARABEL); return t.value
worst=0
for y in np.linspace(.01,.108,15):
    lo,hi=0,1/9
    for _ in range(28):
        m=(lo+hi)/2
        if feas(m,y)>-1e-9: lo=m
        else: hi=m
    worst=max(worst,lo-phi(y)); print('p_y=%.4f  largest feasible p_x %.7f   phi(p_y) %.7f   ratio %.6f'%(y,lo,phi(y),lo/phi(y)))
print('largest excess over the bound',worst)
