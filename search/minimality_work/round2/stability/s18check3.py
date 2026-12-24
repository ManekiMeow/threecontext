# Check the deficiency-vector (Bloch) identities on the S18 pairs of the blow-ups (t = 1).
from lib import *
import numpy as np, itertools
def bloch(y):
    y=y/np.linalg.norm(y)
    return np.array([2*np.real(np.conj(y[0])*y[1]),2*np.imag(np.conj(y[0])*y[1]),abs(y[0])**2-abs(y[1])**2])
def run(R,a,yc,zc,name):
    n=R.n; ctx=R.ctx; psi=R.psi
    A=[i for i in range(n) if ctx[i]==a]; Y=[i for i in range(n) if ctx[i]==yc]; Z=[i for i in range(n) if ctx[i]==zc]
    G={}
    for i in range(n):
        v=R.V[:,i]; ph=np.vdot(v,psi); G[i]=v*(np.conj(ph)/abs(ph)) if abs(ph)>1e-12 else v
    d=pairdata(R,a,yc); q=d['secX'][:,0]
    s={i:np.real(np.vdot(G[i],psi)) for i in G}
    al={i:np.vdot(q,G[i]) for i in A}
    ya={i:np.array([3*s[i],al[i]]) for i in A}
    zh=np.array([0,0,1.0])
    dv={i:zh-bloch(ya[i]) for i in A}
    u={i:1-9*s[i]**2 for i in A}
    err=[]
    err.append(max(abs(np.linalg.norm(dv[i]-zh)-1) for i in A))
    err.append(np.linalg.norm(sum(dv[i] for i in A)-2*zh))
    err.append(max(abs(dv[i]@dv[i]-4*u[i]) for i in A))
    adj=lambda i,j: abs(np.vdot(G[i],G[j]))>1e-9
    PiZ=sum(np.outer(G[i],G[i].conj()) for i in Z); r=PiZ@q; t=np.real(np.vdot(q,r))
    beta={z:np.vdot(q,G[z]) for z in Z}
    sizes={}
    for z in Z:
        N=[i for i in A if adj(i,z)]; sizes[len(N)]=sizes.get(len(N),0)+1
        Lam=sum(np.outer(ya[i],ya[i].conj()) for i in N)
        w=np.array([s[z],beta[z]])
        err.append(np.linalg.norm(Lam@w-np.diag([3,1])@w))
        K=np.diag([3,1])-Lam; ev=np.linalg.eigvalsh(K)
        err.append(abs(min(abs(ev))))   # K is rank <= 1 (one zero eigenvalue)
        DN=sum(dv[i] for i in N)
        if len(N)==3: err.append(abs(sum(dv[i]@dv[j] for i,j in itertools.combinations(N,2))))
        if len(N)==2: err.append(abs(dv[N[0]]@dv[N[1]]-(2-2*u[N[0]]-2*u[N[1]])))
        if len(N)==4: err.append(np.linalg.norm(DN-2*zh))
    for y in Y:
        N=[i for i in A if adj(i,y)]
        Lam=sum(np.outer(ya[i],ya[i].conj()) for i in N)
        th=np.vdot(r,G[y]); w=np.array([s[y],2*th])
        err.append(np.linalg.norm(Lam@w-np.diag([3,0])@w))
    tot=sum(dv[i]@dv[j] for i,j in itertools.combinations(A,2))
    mind=min(dv[i]@dv[j] for i,j in itertools.combinations(A,2))
    print(f"{name}: t={t:.6f} Z-nbhd sizes {sizes}; max identity error {max(err):.2e}; sum_pairs d.d = {tot:.2e}; min d.d = {mind:.4f} (>= -1/2)")
for nm,(a,yc,zc) in [('point-C',(0,1,2)),('point-B',(0,2,1))]:
    run(blowup(nm),a,yc,zc,nm)
