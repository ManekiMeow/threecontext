# local search for the maximal trace norm of 10x10 +-1 matrices
import os; os.environ["OMP_NUM_THREADS"]="1"
import numpy as np, time
rng=np.random.default_rng(1)
def tn(M): return np.linalg.svd(M,compute_uv=False).sum()
best=0; bestM=None; t0=time.time()
n=10
while time.time()-t0<50:
    M=rng.choice([-1.0,1.0],size=(n,n)); v=tn(M)
    improved=True
    while improved:
        improved=False
        for i in range(n):
            for j in range(n):
                M[i,j]*=-1; w=tn(M)
                if w>v+1e-12: v=w; improved=True
                else: M[i,j]*=-1
    if v>best+1e-9:
        best=v; bestM=M.copy(); print("best", best, "sv", np.round(np.linalg.svd(M,compute_uv=False),4), flush=True)
print("final best", best, "10*sqrt(10)=",10*np.sqrt(10))
np.save("best_pm1_10.npy", bestM)
