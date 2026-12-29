"""Check of C8-RAYS: p ee^* + q e'e'^* <= diag(9,1) iff p(1+t) <= 9+t, q(1+t') <= 9+t', (9+t-p(1+t))(9+t'-q(1+t')) >= pq(1-K)^2 (e, e' unit, conj(r)r' = -K);
largest star size by K; edges on M-orthogonal lines."""
import numpy as np
rng=np.random.default_rng(0); D=np.diag([9.,1.]); bad=0; tot=0
def vec(r): v=np.array([3.0+0j,r])/np.sqrt(9+abs(r)**2); return v      # (3s, lam)/norm with lam/s = r -> (3, r)
for _ in range(200000):
    K=rng.choice([-1,1])*np.exp(rng.uniform(-1.5,3)); t=np.exp(rng.uniform(-5,5)); r=np.sqrt(t)*np.exp(1j*rng.uniform(0,6.3)); r2=-K/np.conj(r); t2=abs(r2)**2
    p,q=rng.integers(1,6,2); e,e2=vec(r),vec(r2); M=D-p*np.outer(e,e.conj())-q*np.outer(e2,e2.conj()); ev=np.linalg.eigvalsh(M)[0]
    a,b=9+t-p*(1+t),9+t2-q*(1+t2); cond=(a>=0)and(b>=0)and(a*b>=p*q*(1-K)**2)
    if abs(ev)>1e-9 and abs(a*b-p*q*(1-K)**2)>1e-7:
        tot+=1; bad+= (ev>=0)!=cond
    nu=(3/K+1)/4; Mx=np.diag([1/12,nu-.25]); assert abs(e.conj()@Mx@e2)<1e-9
print("frame condition mismatches:",bad,"of",tot)
def star(K):
    best=0
    for t2 in np.exp(np.linspace(-18,8,4001)):
        q=(72+8*t2)/(8*(1+t2)+(1-K)**2); best=max(best,q)
    return best
for nu in (0.001,0.1,0.2,0.249,0.251,0.3,0.4,0.5,0.6,0.75,0.9):
    K=3/(4*nu-1); print("nu %.3f K %.3f  sup of star size %.4f"%(nu,K,star(K)))
