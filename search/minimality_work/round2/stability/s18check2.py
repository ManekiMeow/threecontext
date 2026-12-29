# Check the two neighbourhood identities on the blow-ups (S18 examples, t=1):
#  sum_y c_y(|N_A(y)|-4) = 4 sum_a tan^2 nu_a - 2/3 ;  sum_z c_z(|N_A(z)|-3) = 1/3 - sum_a tan^2 (t - nu'_a)
from lib import *
import numpy as np
def s18ids(R,a,y,z,name):
    V=R.V; ctx=R.ctx
    A=[i for i in range(R.n) if ctx[i]==a]; Y=[i for i in range(R.n) if ctx[i]==y]; Z=[i for i in range(R.n) if ctx[i]==z]
    d=pairdata(R,a,y)
    assert len(d['kap'])==8 and d['secX'].shape[1]==1, (len(d['kap']),d['secX'].shape)
    q=d['secX'][:,0]
    psi=R.psi
    g=lambda i: V[:,i]
    s=lambda i: np.vdot(g(i),psi)
    # rephase events so that <g|psi> > 0
    G={}
    for i in range(R.n):
        v=g(i); ph=np.vdot(v,psi); G[i]=v*(np.conj(ph)/abs(ph)) if abs(ph)>1e-12 else v
    c={i:abs(np.vdot(G[i],psi))**2 for i in G}
    PiZ=sum(np.outer(G[i],G[i].conj()) for i in Z)
    r=PiZ@q; t=np.real(np.vdot(q,r))
    alpha={i:np.vdot(q,G[i]) for i in A}
    theta={i:np.vdot(r,G[i]) for i in Y}
    beta={i:np.vdot(q,G[i]) for i in Z}
    adj=lambda i,j: abs(np.vdot(G[i],G[j]))>1e-9
    tan2={i:abs(alpha[i])**2/(9*c[i]) for i in A}
    nu={i:sum(abs(theta[j])**2 for j in Y if adj(i,j)) for i in A}
    nup={i:sum(abs(beta[j])**2 for j in Z if adj(i,j)) for i in A}
    NY={j:sum(adj(i,j) for i in A) for j in Y}; NZ={j:sum(adj(i,j) for i in A) for j in Z}
    lhsY=sum(c[j]*(NY[j]-4) for j in Y); rhsY=4*sum(tan2[i]*nu[i] for i in A)-2/3
    lhsZ=sum(c[j]*(NZ[j]-3) for j in Z); rhsZ=1/3-sum(tan2[i]*(t-nup[i]) for i in A)
    print(f"{name}: t={t:.6f} |Y|={len(Y)} |Z|={len(Z)}  Y-id: {lhsY:.12f} vs {rhsY:.12f}   Z-id: {lhsZ:.12f} vs {rhsZ:.12f}")
    print("   sum|theta|^2 =",sum(abs(theta[j])**2 for j in Y)," <= t(1-t) =",t*(1-t), "  sum|beta|^2 =",sum(abs(beta[j])**2 for j in Z))
for nm in ['point-C','point-B','B-C']:
    R=blowup(nm)
    sizes={k:sum(1 for i in range(R.n) if R.ctx[i]==k) for k in set(R.ctx)}
    ks=sorted(sizes,key=lambda k:sizes[k])
    print(nm,sizes)
    for a in ks:
        if sizes[a]!=10: continue
        for y in ks:
            if y==a: continue
            z=[k for k in ks if k not in (a,y)][0]
            try:
                s18ids(R,a,y,z,f"{nm} A={a} Y={y} Z={z}")
            except AssertionError as e:
                print(f"{nm} A={a} Y={y}: not S18 {e}")
