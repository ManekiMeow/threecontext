import numpy as np, itertools, time, sys
from exact import *
d=np.load('path_center.npz'); A0,B0=d['A'],d['B']
def mats(z,K):
    a01,a02,a03,a11,a12,a13,a22,a23,a33,b01=z; b02=-a13-a33; b12=a12+a13+a23-b01-b02; b11=-2*a12-a22-2*b01; b00=-K-a11-2*(a01+a02+a03); a00=8*K/45
    A=np.array([[a00,a01,a02,a03],[a01,a11,a12,a13],[a02,a12,a22,a23],[a03,a13,a23,a33]],float); B=np.array([[b00,b01,b02],[b01,b11,b12],[b02,b12,a33]],float); return A,B
z0=np.array([A0[0,1],A0[0,2],A0[0,3],A0[1,1],A0[1,2],A0[1,3],A0[2,2],A0[2,3],A0[3,3],B0[0,1]])
# quadratic model of -logdet at the centre gives a metric for rounding
def ld(z,K=1.0):
    A,B=mats(z,K); a=np.linalg.eigvalsh(A); b=np.linalg.eigvalsh(B)
    return -np.inf if min(a[0],b[0])<=0 else np.log(a).sum()+np.log(b).sum()
from itertools import product
E=np.eye(10); lin=[mats(E[i],0.0) for i in range(10)]; Ai,Bi=np.linalg.inv(A0),np.linalg.inv(B0)
H=np.array([[np.trace(Ai@lin[i][0]@Ai@lin[j][0])+np.trace(Bi@lin[i][1]@Bi@lin[j][1]) for j in range(10)] for i in range(10)])
L=np.linalg.cholesky(H).T
# LLL-reduce the lattice Z^10 in the metric H, then Babai rounding
def lll(B,delta=.99):
    B=B.copy(); n=B.shape[1]; U=np.eye(n,dtype=object).astype(int)
    def gs():
        Q=np.zeros_like(B); mu=np.eye(n)
        for i in range(n):
            Q[:,i]=B[:,i]
            for j in range(i): mu[i,j]=B[:,i]@Q[:,j]/(Q[:,j]@Q[:,j]); Q[:,i]-=mu[i,j]*Q[:,j]
        return Q,mu
    k=1; Q,mu=gs()
    while k<n:
        for j in range(k-1,-1,-1):
            q=int(round(mu[k,j]))
            if q: B[:,k]-=q*B[:,j]; U[:,k]-=q*U[:,j]; Q,mu=gs()
        if Q[:,k]@Q[:,k]>=(delta-mu[k,k-1]**2)*(Q[:,k-1]@Q[:,k-1]): k+=1
        else: B[:,[k-1,k]]=B[:,[k,k-1]]; U[:,[k-1,k]]=U[:,[k,k-1]]; Q,mu=gs(); k=max(k-1,1)
    return B,U
R,U=lll(L); Ri=np.linalg.inv(R); rng=np.random.default_rng(0)
print('lengths of the reduced basis in the metric',np.round(np.linalg.norm(R,axis=0),1))
best=None; t=time.time()
for m in range(1,400):
    K=45*m; y=Ri@(L@(z0*K))        # coordinates of the centre in the reduced basis
    for tr in range(400):
        c=np.round(y+ (rng.normal(size=10)*.45 if tr else 0)).astype(int); z=U@c; A,B=mats(z,K)
        if np.linalg.eigvalsh(A)[0]>1e-9 and np.linalg.eigvalsh(B)[0]>1e-9:
            Ai_=[[int(round(x)) for x in r] for r in A]; Bi_=[[int(round(x)) for x in r] for r in B]
            if posdef(Ai_) and posdef(Bi_): best=(K,Ai_,Bi_); break
    if best or time.time()-t>90: break
print(best)
