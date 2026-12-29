"""Vertex criterion (guidance + check). K = K_AB, K' = K_BC 2x2 (2xk) with singular values (k8,k9), (k8',k9'), c = |U_99|^2 the
squared overlap at the common vertex of the two top singular vectors.  Phi = sqrt(c a^2 + (1-c) b^2) - (c g + (1-c) d),
a = q8 q8' + q9 q9', b = q8 q9' + q9 q8', q = k sqrt(1-k^2), g = k8^2 k8'^2 + k9^2 k9'^2, d = k8^2 k9'^2 + k9^2 k8'^2.
Claim: min over the third subspace coupling of Re tr(K_AB K_BC K_CA) equals -Phi, so the triple constraint needs Phi >= 1/8."""
import os
os.environ.setdefault("OMP_NUM_THREADS","1")
import numpy as np
def Phi(k8,k9,l8,l9,c):
    q=lambda k:k*np.sqrt(np.clip(1-k*k,0,1))
    a=q(k8)*q(l8)+q(k9)*q(l9); b=q(k8)*q(l9)+q(k9)*q(l8)
    g=k8**2*l8**2+k9**2*l9**2; d=k8**2*l9**2+k9**2*l8**2
    return np.sqrt(np.clip(c*a*a+(1-c)*b*b,0,None))-(c*g+(1-c)*d)
# check of the claim: sample random contractions Z and compare
rng=np.random.default_rng(1); gap=1e9; viol=0
for _ in range(300):
    k=np.sort(rng.uniform(0,1,2)); l=np.sort(rng.uniform(0,1,2)); w=rng.uniform(0,np.pi/2)
    U=np.array([[np.cos(w),np.sin(w)],[-np.sin(w),np.cos(w)]]); X=np.diag(k)@U@np.diag(l)
    Y=np.diag(np.sqrt(1-k**2))@X@np.diag(np.sqrt(1-l**2))
    val=np.linalg.svd(Y,compute_uv=False).sum()-np.sum(X**2); gap=min(gap,1); viol=max(viol,abs(val-Phi(k[0],k[1],l[0],l[1],np.cos(w)**2)))
print("closed form of ||Y||_1-||X||^2 vs Phi, max err %.1e"%viol)
D=lambda k8,k9:np.abs(k8**2-.25)+np.abs(k9**2-.25)
g=np.linspace(0,1,81); K8,K9=np.meshgrid(g,g,indexing='ij'); m=(K8<=K9)&((K8-.5)**2+(K9-.5)**2<=.25+1e-9)
P=np.column_stack([K8[m],K9[m]]); DP=D(P[:,0],P[:,1]); cs=np.linspace(0,1,41)
for t in (0.577,0.6,0.6124,0.65,2/3,0.7,0.75):
    I=P[(DP>=t)&(DP<=t+0.03)] if t<0.75 else P[DP>=t]
    best=0
    J=P[DP>=0.3]; DJ=D(J[:,0],J[:,1])
    for p in P[DP>=t]:
        v=np.max([Phi(p[0],p[1],J[:,0],J[:,1],c) for c in cs],axis=0); ok=v>=.125
        if ok.any(): best=max(best,DJ[ok].max())
    print("D>=%.4f : largest D' allowed by Phi>=1/8 (grid 1/80) = %.4f"%(t,best))
