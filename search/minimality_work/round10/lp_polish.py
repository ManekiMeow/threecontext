"""Bound the leftover r.x of a stored certificate with the linear rows of the model and the diagonals of its Gram blocks; adds the multipliers found to the certificate.
usage: lp.py TAG IN.npz|- OUT.npz THREADS [MINOR]"""
from lp_tools import *; import clarabel
tag,inp,out,thr=sys.argv[1],sys.argv[2],sys.argv[3],int(sys.argv[4]); t=time.time(); m=load(tag,S+f'split/{tag}.npz')
if inp!='-': d=np.load(inp); m.ye,m.yp,m.yb=d['ye'],d['yp'],d['yb']
yb,_=clip(m,m.yb); yp=np.maximum(0,m.yp); r=comb(m,m.ye,yp,yb); print('start constant %.5f price %.5f, leftover at the model point %.5f, sum |r x| %.5f'%(r[0],price(m,r)[0],r[1:]@m.x[1:m.n],abs(r[1:]*m.x[1:m.n]).sum()),'%.0fs'%(time.time()-t),flush=True)
D=m.B[np.flatnonzero(m.diag)]; wd=np.maximum(1,abs(D).max(axis=1).toarray().ravel()); nz=np.flatnonzero(np.diff(D.indptr)>0); D=D[nz]; wd=wd[nz]
B=np.where(m.b>0,1.,0.); 
for k,i in m.ids.items():
    if i==0: B[i]=0
    elif k[0] in('twice','moment'): B[i]=10
    elif m.cls[i]>=0: B[i]=1. if k[1]=='r' else 2. if k[0]=='energy' else 10.
n=m.n; I=sparse.identity(n,format='csr')[1:]; e0=sparse.csr_matrix(([1.],([0],[0])),shape=(1,n))
E=(sparse.diags(1/m.se)@m.E).tocsr(); keep=np.sort(m.keep); E=E[keep]; P=(sparse.diags(1/m.sp)@m.P).tocsr(); D2=(sparse.diags(1/wd)@D).tocsr()
A=sparse.vstack([e0,E,-P,-D2,I,-I]).tocsc(); b=np.concatenate([[1.],np.zeros(E.shape[0]+P.shape[0]+D2.shape[0]),B[1:],B[1:]]); q=-r.copy(); q[0]=0
cones=[clarabel.ZeroConeT(1+E.shape[0]),clarabel.NonnegativeConeT(len(b)-1-E.shape[0])]; s=clarabel.DefaultSettings(); s.verbose=True; s.max_threads=thr; s.direct_solve_method='faer'; s.max_iter=200; s.tol_gap_abs=1e-7; s.tol_gap_rel=1e-7; s.tol_feas=1e-9; s.time_limit=1500.
print('LP',A.shape,A.nnz,flush=True); a=clarabel.DefaultSolver(sparse.csc_matrix((n,n)),q,A,b,cones,s).solve(); z=np.array(a.z); print(a.status,'max leftover %.6f'%(-a.obj_val),'%.0fs'%(time.time()-t),flush=True)
o=1; ze=z[o:o+E.shape[0]]; o+=E.shape[0]; zp=np.maximum(0,z[o:o+P.shape[0]]); o+=P.shape[0]; zd=np.maximum(0,z[o:o+D2.shape[0]]); o+=D2.shape[0]
# q + A'z = 0  =>  r + (lambda P + delta D) - ze E = box part
ye=m.ye.copy(); ye[keep]-=ze/m.se[keep]; yp2=yp+zp/m.sp; yb2=yb.copy(); g=np.flatnonzero(m.diag)[nz]; yb2[g]+=zd/wd*m.d2[g]
r2=comb(m,ye,yp2,yb2); p,a2,C,M=price(m,r2); print('new constant %.6f price %.6f sum %.6f'%(r2[0],p,r2[0]+p),'without sign rule %.6f'%price(m,r2,False)[0],'%.0fs'%(time.time()-t)); np.savez(out,ye=ye,yp=yp2,yb=yb2,x=np.array(a.x))
