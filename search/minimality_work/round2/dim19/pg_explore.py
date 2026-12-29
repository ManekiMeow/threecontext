import os; os.environ["OMP_NUM_THREADS"]="1"
import json, numpy as np, itertools
d=json.load(open('/tmp/claude-0/s/787916103361/scratchpad/min30/pg1010_realization.json'))
G=np.array(d['gram']); p=np.array(d['prob']); N=np.array(d['N_AB']); Rl=d['R']
n=G.shape[0]; print("n",n, "theta", d['theta'])
w,U=np.linalg.eigh(G); r=(w>1e-9).sum(); print("rank", r, "top eigs", np.round(w[-5:],4))
V=(U[:,w>1e-9]*np.sqrt(w[w>1e-9])).T  # columns = vectors
A=list(range(10)); B=list(range(10,20)); C=list(range(20,n))
print("sum p A,B,C", p[A].sum(), p[B].sum(), p[C].sum())
# psi: use leading eigenvector-ish: psi = sum s_x g_x / 3 normalised
s=np.sqrt(p)
psi=V@s; psi/=np.linalg.norm(psi)
for X,name in [(A,'A'),(B,'B'),(C,'C')]:
    pr=np.abs(psi@V[:,X])**2
    print(name, "sum |<psi|g>|^2 =", pr.sum())
GAB=G[np.ix_(A+B,A+B)]; wab=np.linalg.eigvalsh(GAB); print("rank A+B gram", (wab>1e-9).sum(), "eigs", np.round(np.sort(wab),4))
VAB=V[:,A+B]
# subspace S_A+S_B
Q,_=np.linalg.qr(VAB); Q=Q[:,:(wab>1e-9).sum()]
psiAB=Q@(Q.T@psi); print("||P_{SA+SB} psi||^2", psiAB@psiAB)
# for each R (maximal indep set), D(R) ambient and D19(R) within S_A+S_B
res=[]
for k,R in enumerate(Rl):
    nonR=[x for x in A+B if x not in R]
    M=V[:,nonR]
    # ambient V_R = (span M)^perp
    Qm,_=np.linalg.qr(M)
    rk=np.linalg.matrix_rank(M,1e-9)
    Qm=Qm[:,:rk]
    pv=psi-Qm@(Qm.T@psi); Damb=pv@pv
    # within S_A+S_B: V19 = (S_A+S_B) cap (span M)^perp
    Mq=Q.T@M  # coordinates in S_A+S_B
    Uq,sq,Vq=np.linalg.svd(Mq); rq=(sq>1e-9).sum()
    comp=Uq[:,rq:]  # basis of complement within S_A+S_B
    ps=Q.T@psi
    D19=np.sum((comp.T@ps)**2)
    res.append((Damb,D19,len(R),p[20+k]))
res=np.array(res)
print("max D ambient", res[:,0].max(), " max D19", res[:,1].max(), " sizes", set(res[:,2]))
print("third-context probs range", res[:,3].min(), res[:,3].max())
print("sorted D19 top 10", np.round(np.sort(res[:,1])[-10:],4))
