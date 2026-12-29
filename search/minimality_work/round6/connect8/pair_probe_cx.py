"""GUIDANCE ONLY: complex version of pair_probe.py (unitary bases)."""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
nz=int(sys.argv[1]); secs=float(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); na=10
def mats(nu,kap):
    C=np.zeros((na,nz),complex); K=np.zeros((na,nz),complex); C[0,0]=K[0,0]=1
    for j in range(1,9): C[j,j]=-.5; K[j,j]=.25
    C[9,9]=np.sqrt(nu); K[9,10]=kap/2
    return C,K
def ru(n): return np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))[0]
def gens(n):
    g=[]
    for i in range(n):
        for j in range(i+1,n):
            S=np.zeros((n,n),complex); S[i,j]=1; S[j,i]=-1; g.append(S)
            S=np.zeros((n,n),complex); S[i,j]=1j; S[j,i]=1j; g.append(S)
    return np.array(g)
gA=gens(na); gZ=gens(nz)
def run(iters=120):
    OA,OZ=ru(na),ru(nz); nu=rng.uniform(.02,.98); k2=rng.uniform(.01,1)*(1-nu)
    def res(OA,OZ,nu,k2):
        C,K=mats(nu,np.sqrt(k2)); G=OA.conj().T@C@OZ; Kk=OA.conj().T@K@OZ; r=(G*Kk.conj()).ravel(); return G,Kk,np.concatenate([r.real,r.imag])
    G,Kk,r=res(OA,OZ,nu,k2); f=r@r; mu=1e-2
    for it in range(iters):
        dG=-np.einsum('tij,jk->tik',gA,G); dK=-np.einsum('tij,jk->tik',gA,Kk)
        J1=(dG*Kk.conj()+G*dK.conj()).reshape(len(gA),-1)
        dG=np.einsum('ij,tjk->tik',G,gZ); dK=np.einsum('ij,tjk->tik',Kk,gZ)
        J2=(dG*Kk.conj()+G*dK.conj()).reshape(len(gZ),-1)
        E9=np.zeros((na,nz),complex); E9[9,9]=1/(2*np.sqrt(max(nu,1e-9))); dG=OA.conj().T@E9@OZ; J3=(dG*Kk.conj()).reshape(1,-1)
        E9=np.zeros((na,nz),complex); E9[9,10]=1/(4*np.sqrt(max(k2,1e-9))); dK=OA.conj().T@E9@OZ; J4=(G*dK.conj()).reshape(1,-1)
        J=np.vstack([J1,J2,J3,J4]); J=np.hstack([J.real,J.imag]).T
        H=J.T@J; g=J.T@r; ok=False
        for _ in range(7):
            st=-np.linalg.solve(H+mu*np.eye(len(H)),g)
            S=np.tensordot(st[:len(gA)],gA,1); T=np.tensordot(st[len(gA):len(gA)+len(gZ)],gZ,1)
            QA=OA@np.linalg.solve(np.eye(na)-S/2,np.eye(na)+S/2); QZ=OZ@np.linalg.solve(np.eye(nz)-T/2,np.eye(nz)+T/2)
            n1=min(max(nu+st[-2],1e-9),1); k1=min(max(k2+st[-1],1e-9),1-n1+1e-9)
            G1,K1,r1=res(QA,QZ,n1,k1); f1=r1@r1
            if f1<f: ok=True; break
            mu*=5
        if not ok: break
        OA,OZ,nu,k2,G,Kk,r=QA,QZ,n1,k1,G1,K1,r1
        if f1<1e-22: f=f1; break
        if f-f1<1e-7*f and it>30: f=f1; break
        f=f1; mu=max(mu/5,1e-10)
    return f,nu,k2,np.abs(OA[0])**2,np.abs(OZ[0])**2,G
t0=time.time(); fs=[]; sol=[]
while time.time()-t0<secs:
    o=run(); fs.append(o[0])
    if o[0]<1e-16: sol.append(o)
fs=np.array(fs); print("complex nz",nz,"runs",len(fs),"solutions",len(sol),"best residuals",np.sort(fs)[:6])
for o in sol[:6]: print("  nu %.4f k2 %.4f min c_a %.2e min c_z %.2e n_z %s"%(o[1],o[2],o[3].min(),o[4].min(),sorted((np.abs(o[5])>1e-6).sum(0).tolist())))
