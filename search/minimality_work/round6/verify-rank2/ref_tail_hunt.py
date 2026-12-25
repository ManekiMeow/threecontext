"""Referee: hunt for counterexamples to RK2-TAIL3 / TAIL2 / TAILSUM on true tails (complex and real), and tests of the ingredients of the
box bound of ref_bb.cpp / bb_tail.py.
(1) random tails (A_R, B_R 2-dim, C_R k-dim in C^n) with Re tr(P_A P_B P_C) = -1/8 only (the lemma's hypothesis: the real part): the
    inequality (*) and the necessary condition k8(1-k8)+k9(1-k9) >= 1/4.
(2) half trace norm of the change of a sign operator under db8, db9, dt, dph <= sqrt2 sqrt(db8^2+db9^2) + dt + sin_max dph.
(3) maximisation (SLSQP, epigraph form, all sign patterns) of min(D_AB,D_AC,D_BC), of D_AC under D_AB >= tau, of the sum."""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 1)
orth=lambda M:np.linalg.qr(M)[0]
P=lambda Q:Q@Q.conj().T
def cos2(X,Y): return np.clip(np.linalg.svd(X.conj().T@Y,compute_uv=False),0,1)
def D(X,Y):   # X two-dimensional
    M=X.conj().T@P(Y)@X; return np.abs(np.linalg.eigvalsh(M)-.25).sum()
def rnd(n,k,cx): return rng.normal(size=(n,k))+(1j*rng.normal(size=(n,k)) if cx else 0)
def tail(n,k,cx):
    """random tail with Re tr = -1/8, by bisection along a random path of C_R"""
    while True:
        A,B=orth(rnd(n,2,cx)),orth(rnd(n,2,cx)); C0,C1=rnd(n,k,cx),rnd(n,k,cx)
        f=lambda t:np.trace(P(A)@P(B)@P(orth(C0*np.cos(t)+C1*np.sin(t)))).real+1/8
        ts=np.linspace(0,np.pi,25); v=[f(t) for t in ts]
        for i in range(24):
            if v[i]*v[i+1]<0:
                a,b=ts[i],ts[i+1]
                for _ in range(60):
                    m=(a+b)/2
                    if f(a)*f(m)<=0: b=m
                    else: a=m
                if abs(f(a))<1e-12: return A,B,orth(C0*np.cos(a)+C1*np.sin(a))
worst=9; sig=9; mx=np.zeros(4)
for t in range(400):
    n,k=[(4,2),(5,2),(5,3),(6,3),(6,4),(4,1),(7,4),(4,3)][t%8]; A,B,C=tail(n,k,t%2==1); L=P(A)@P(B)+P(B)@P(A); Q=P(C)
    def sg(X):
        w,V=np.linalg.eigh(X.conj().T@Q@X-np.eye(2)/4); T=X@V; return (T*np.sign(w))@T.conj().T
    W=sg(A)+sg(B); dac,dbc,dab=D(A,C),D(B,C),D(A,B)
    for mu in (0,.4,1.3,3,9,40):
        r=np.clip(np.linalg.eigvalsh(W-mu*L),0,None).sum()-mu/4-np.trace(W).real/4; worst=min(worst,r-dac-dbc)
    s=cos2(A,B); sig=min(sig,(s*(1-s)).sum()-.25); mx=np.maximum(mx,[min(dab,dac,dbc),dab+dac+dbc,dac if dab>=.75 else 0,dac+dbc if dab>=7/12 and min(dac,dbc)>.5 else 0])
print("(1) 400 random tails: min slack of (*) %.2e, min of sum k(1-k) - 1/4: %.2e; max of min(D) %.4f, of sum %.4f"%(worst,sig,mx[0],mx[1]))
gap=9
for t in range(5000):
    b=rng.uniform(0,np.pi/4,2); T,ph=rng.uniform(0,np.pi,2); s=rng.choice([1e-3,.05,.3]); db=rng.uniform(-s,s,2); dt=rng.uniform(-s,s); dp=rng.uniform(-s,s); refl=t%3>0
    def Wm(b,T,ph):
        u8=np.array([np.cos(b[0]),np.sin(b[0]),0,0]); u9=np.array([0,0,np.cos(b[1]),np.sin(b[1])])
        if not refl: return np.outer(u8,u8)+np.outer(u9,u9)
        a=np.cos(T/2)*u9+np.exp(1j*ph)*np.sin(T/2)*u8; return 2*np.outer(a,a.conj())-np.outer(u8,u8)-np.outer(u9,u9)
    d=np.linalg.eigvalsh(Wm(b+db,T+dt,ph+dp)-Wm(b,T,ph)); half=np.clip(d,0,None).sum()
    lo,hi=min(T,T+dt),max(T,T+dt); sm=1 if lo<=np.pi/2<=hi else max(abs(np.sin(lo)),abs(np.sin(hi)))
    bd=np.sqrt(2)*np.hypot(*db)+(abs(dt)+sm*abs(dp) if refl else 0); gap=min(gap,(bd-half)/max(bd,1e-9))
print("(2) change of the sign operators: min relative slack over 5000 cases %.3f (>= 0)"%gap)
def opt(n,k,cx,goal,tau=None,reps=6,tmax=12):
    dims=[2,2,k]; m=n*sum(dims); best=(-9,None); t0=time.time()
    def unp(v):
        w=v[:m]+(1j*v[m:2*m] if cx else 0); out=[];i=0
        for d in dims: out.append(orth(w[i:i+n*d].reshape(n,d))); i+=n*d
        return out
    def tr(v): A,B,C=unp(v); return np.trace((A.conj().T@B)@(B.conj().T@C)@(C.conj().T@A)).real+1/8
    Ds=lambda v:(lambda A,B,C:np.array([D(A,B),D(A,C),D(B,C)]))(*unp(v))
    while time.time()-t0<tmax:
        x0=rng.normal(size=(2*m if cx else m))
        if goal=='maxmin':
            r=minimize(lambda z:-z[-1],np.append(x0,.3),constraints=[{'type':'eq','fun':lambda z:tr(z[:-1])},{'type':'ineq','fun':lambda z:Ds(z[:-1])-z[-1]}],method='SLSQP',options={'maxiter':150}); v=r.x[:-1]; val=Ds(v).min()
        elif goal=='sum':
            r=minimize(lambda z:-Ds(z).sum(),x0,constraints=[{'type':'eq','fun':tr}],method='SLSQP',options={'maxiter':150}); v=r.x; val=Ds(v).sum()
        else:
            r=minimize(lambda z:-Ds(z)[1],x0,constraints=[{'type':'eq','fun':tr},{'type':'ineq','fun':lambda z:Ds(z)[0]-tau}],method='SLSQP',options={'maxiter':150}); v=r.x; val=Ds(v)[1] if Ds(v)[0]>=tau-1e-7 else -9
        if abs(tr(v))<1e-7 and val>best[0]: best=(val,np.round(Ds(v),4))
    return best
if __name__=="__main__":
    for n,k in ((4,2),(5,3),(6,4)):
        for cx in (False,True):
            print("(3) n=%d k=%d %s: max-min %.4f %s"%((n,k,"cplx" if cx else "real")+opt(n,k,cx,'maxmin',tmax=7)),"; sum %.4f %s"%opt(n,k,cx,'sum',tmax=5),flush=True)
    for tau,cl in ((.75,.58),(2/3,.70),(7/12,.745)):
        print("(3) D_AB >= %.4f: max D_AC found"%tau,["%.4f"%opt(n,k,cx,'tail2',tau,tmax=4)[0] for n,k in ((4,2),(5,3)) for cx in (False,True)],"claimed <=",cl,flush=True)
