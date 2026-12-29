"""Referee: event-level test of the CONCLUSIONS of RK2-DEG+ and RK2-D5.  Their proofs use only the pair (A,X): orthonormal families with overlap
matrix G (10 x |X|), psi in both spans with positive components, c_a <= 1/9, S_A cap S_X = C psi, at most two rigid events.  Such pairs exist
without a third context, so tr|Y_X| = sum_{j>=2} |sigma_j(G)^2 - 1/4| can be MINIMISED over real G with a given support of degrees <= 3:
variables G (support entries), s = s_A; constraints G G^T s = s, |s| = 1, 0.02 <= s_a <= 1/3, sigma_2(G) <= 1 (s_X = G^T s >= 0).
Random supports (|X| = 10, 11, 12), planted supports of the exceptional structure (4,6) (alpha, beta), and sparse supports (RK2-D5)."""
import os, sys, time, itertools
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from scipy.optimize import minimize
seed=int(sys.argv[1]); T=float(sys.argv[2]); rng=np.random.default_rng(seed)
def conn(M):
    seen={0}; st=[0]
    while st:
        a=st.pop()
        for x in np.nonzero(M[a])[0]:
            for b in np.nonzero(M[:,x])[0]:
                if b not in seen: seen.add(b); st.append(b)
    return len(seen)==10
def valid(M): return M.sum(1).max()<=3 and M.sum(0).max()<=3 and M.sum(1).min()>0 and M.sum(0).min()>0 and conn(M)
def rand(lim=3):
    while True:
        nx=int(rng.integers(10,13)); M=np.zeros((10,nx),int); cells=[(a,x) for a in range(10) for x in range(nx)]; rng.shuffle(cells)
        for a,x in cells:
            if M[a].sum()<lim and M[:,x].sum()<3: M[a,x]=1
        for _ in range(int(rng.integers(0,4))): M[rng.integers(10),rng.integers(nx)]=0
        if valid(M): return M
pasch=[[0,2,4],[0,3,5],[1,2,5],[1,3,4]]
def planted():
    while True:
        s=[[6,7,8],[6,6,7]][int(rng.integers(2))]; bl=pasch+[[0,1,s[0]],[2,3,s[1]],[4,5,s[2]]]
        if rng.random()<.3: bl[4+int(rng.integers(3))].pop()
        for _ in range(int(rng.integers(3,6))): bl.append(list(rng.choice([6,7,8,9],size=int(rng.integers(1,4)),replace=False)))
        M=np.zeros((10,len(bl)),int)
        for x,b in enumerate(bl): M[b,x]=1
        if valid(M): return M
def solve(M):
    ix=np.nonzero(M); m=len(ix[0]); G0=np.zeros(M.shape)
    def G(v): g=G0.copy(); g[ix]=v[:m]; return g
    W=M*rng.uniform(.6,1.4,M.shape)            # start: scale to near-uniform row and column masses (Sinkhorn), then Perron normalisation
    for _ in range(60): W=W/W.sum(1,keepdims=True)/10; W=W/W.sum(0,keepdims=True)/M.shape[1]
    W=W/W.sum(1,keepdims=True)/10; g=W/np.sqrt(W.sum(1,keepdims=True)*W.sum(0,keepdims=True)); u,s,vh=np.linalg.svd(g); g/=s[0]; g*=rng.choice([1,1,1,-1],M.shape) if rng.random()<.3 else 1
    x0=np.append(g[ix],np.abs(u[:,0]))
    f=lambda v:np.abs(np.sort(np.linalg.eigvalsh(G(v)@G(v).T))[:-1]-.25).sum()
    eq=lambda v:np.append(G(v)@(G(v).T@v[m:])-v[m:],v[m:]@v[m:]-1)
    iq=lambda v:np.concatenate([1/3-v[m:],v[m:]-.02,[.9999-np.sort(np.linalg.eigvalsh(G(v)@G(v).T))[-2]],G(v).T@v[m:]-.005])
    r=minimize(f,x0,constraints=[{'type':'eq','fun':eq},{'type':'ineq','fun':iq}],method='SLSQP',options={'maxiter':120,'ftol':1e-9}); v=r.x
    if abs(eq(v)).max()<1e-7 and iq(v).min()>-1e-7: return f(v),G(v),v[m:]
    return None
for nm,gen in (("random supports, degrees <= 3",rand),("planted (4,6) supports",planted),("sparse supports (|N_X(a)| <= 2)",lambda:rand(2))):
    t0=time.time(); n=k=0; best=(9,)
    while time.time()-t0<T:
        M=gen(); n+=1; r=solve(M)
        if r is None: continue
        k+=1
        load=max(sum(M[:,x].sum()-1 for x in np.nonzero(M[a])[0]) for a in range(10))
        if r[0]<best[0]: best=(r[0],M.shape[1],load,int((r[2]>1/3-1e-6).sum()))
    print("seed %d %s: %d supports, %d solved; min tr|Y_X| = %.4f (|X| = %s, max load %s, rigid events %s); claimed %s"%((seed,nm,n,k)+tuple(best if k else (9,0,0,0))+(">= 3/4" if "sparse" in nm else "> 0.5833",)),flush=True)
