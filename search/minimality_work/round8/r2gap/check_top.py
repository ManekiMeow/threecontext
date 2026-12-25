"""round8/r2gap: R2G-TOP and R2G-SMALL' checks.
(1) numerical check on synthetic models (builder of round7/check_str.py, as in check_rg.py) of the identities behind R2G-TOP:
    tr(P_L P_B1 P_C1) = tr(N Lam), N = J J^*, spec N minus {0} = 1 - spec(Gamma^*Gamma), negative eigenvalues of Lam = (kappa^2 - kappa)/2,
    and the inequality eps <= (1 - 4 q^2)/(4 - 4 dmax^2), q^2 = sum (kappa_j - 1/2)^2, dmax = max |kappa_j - 1/2|.
(2) rigorous (mpmath interval arithmetic, outward rounding) maximisation of the R2G-TOP bound under D_BC >= 7/12.
(3) exact rational check of the R2G-SMALL' thresholds."""
import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np, mpmath
from fractions import Fraction as Fr
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"check_rg.py")).read().split("err={}")[0])  # q, P, H, tn, model, rng
rng=np.random.default_rng(5)
mx={}; up=lambda k,v: mx.__setitem__(k,max(mx.get(k,-9),float(v))); tight=[]
for t in range(48):
    e,n1,k=[(1,6,2),(1,7,3),(1,8,4),(2,6,2),(2,7,3),(2,8,4)][t%6]
    n,(m,L,B1,C1,bN,cN,ph,R1)=model(e,n1,k,[.3,1,3,6][t%4])
    Gam=H(ph)@L; Jm=H(R1)@L; G=H(Gam)@Gam; eps=np.trace(G).real; N=Jm@H(Jm)          # N on R1 coordinates
    PB1=H(R1)@P(B1)@R1; PC1=H(R1)@P(C1)@R1; Lam=(PB1@PC1+PC1@PB1)/2
    up("|tr(P_L P_B1 P_C1) - tr(N Lam)|",abs(np.trace(H(L)@P(B1)@P(C1)@L)-np.trace(N@Lam)))
    up("|spec N - (1 - spec G)|",np.abs(np.sort(np.linalg.eigvalsh(N))[-2:]-np.sort(1-np.linalg.eigvalsh(G))).max())
    kap=np.linalg.svd(H(B1)@C1,compute_uv=False)
    lneg=np.sort(np.linalg.eigvalsh(Lam))[:2]
    up("|neg eig Lam - (kappa^2-kappa)/2|",np.abs(lneg-np.sort((kap**2-kap)/2)).max())
    d=kap-.5; bound=(1-4*(d**2).sum())/(4-4*(d**2).max()); old=(4/3)*(.25-(d**2).sum())
    up("eps - R2G-TOP bound (must be <= 0)",eps-bound); up("R2G-TOP bound - old bound (must be <= 0)",bound-old); tight.append(bound-eps)
    DBC=np.abs(kap**2-.25).sum(); up("|D_BC - sum|kappa^2-1/4||",abs(DBC-tn(H(B1)@P(C1)@B1-np.eye(2)/4)))
print("48 synthetic models, eps in [0, 0.25):")
for k_,v in mx.items(): print("  max %s = %.2e"%(k_,v))
print("  min slack of R2G-TOP = %.2e"%min(tight))
# (2) interval maximisation: feasible (x,y), 0 <= x <= y <= 1/2, x+x^2+y+y^2 >= 7/12; bound f = (1-4x^2-4y^2)/(4-4y^2)
iv=mpmath.iv; iv.prec=80
def xmin(c): return (-1+iv.sqrt(1+4*c))/2
y0=(-1+np.sqrt(1+7/6))/2; y1=(-1+np.sqrt(1+7/3))/2
def gup(lo,hi):   # rigorous upper bound of max f over y in [lo,hi], x >= xmin(7/12-y-y^2) (x decreasing in y; f decreasing in x)
    Y=iv.mpf([lo,hi]); c=iv.mpf(7)/12-Y-Y*Y
    chi=iv.mpf(7)/12-iv.mpf(hi)-iv.mpf(hi)**2     # smallest c on the box -> smallest xmin
    xl=xmin(chi) if chi.b>0 else iv.mpf(0)
    xl=iv.mpf([max(xl.a,0),max(xl.a,0)])
    return (1-(3+4*xl*xl)/(4-4*iv.mpf(lo)**2)).b   # f = 1 - (3+4x^2)/(4-4y^2) is decreasing in x and in y: max at (xl, lo)
# the region y < y0 is empty (x<=y and x+x^2+y+y^2 >= 7/12 force 2(y+y^2) >= 7/12), and for y >= y1, f <= (1-4y^2)/(4-4y^2) <= f(0,y1)
lo_y=mpmath.mpf(y0)-mpmath.mpf('1e-12'); cnt=0; best=0; target=mpmath.mpf('0.1479')
stack=[(lo_y,mpmath.mpf('0.5'))]
while stack:
    a,b=stack.pop(); cnt+=1; u=gup(a,b)
    if u<target: best=max(best,u); continue
    if b-a<1e-9: raise SystemExit("fail at %s"%a)
    mid=(a+b)/2; stack+= [(a,mid),(mid,b)]
print("R2G-TOP interval bisection on y in [y0-1e-12, 1/2]: %d intervals, all with upper bound < %s (max certified bound %s)"%(cnt,target,mpmath.nstr(best,8)))
ys=np.linspace(y0,y1,200001); xs=(-1+np.sqrt(1+4*(7/12-ys-ys**2)))/2; f=(1-4*xs**2-4*ys**2)/(4-4*ys**2)
print("  numerical max of the bound on the curve: %.6f at y = %.5f, x = %.5f"%(f.max(),ys[f.argmax()],xs[f.argmax()]))
# (3) exact rational thresholds for R2G-SMALL': (3m/4) e (1 + 3e/4) <= (29/600)^2
for m_,e_ in ((1,Fr(31,10000)),(2,Fr(31,20000))):
    lhs=Fr(3*m_,4)*e_*(1+Fr(3,4)*e_); rhs=Fr(29,600)**2
    print("  R2G-SMALL' m=%d eps=%s: (3m/4)eps(1+3eps/4) = %.10f <= (29/600)^2 = %.10f : %s"%(m_,e_,float(lhs),float(rhs),lhs<=rhs))
