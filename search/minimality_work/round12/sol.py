"""usage: sol.py IN.pkl OUT.npz THREADS MODE [key=value]. MODE: shift | max:EXPR | min:EXPR ; EXPR and the options row=EXPR are linear in t(k), l(k), x(k) = numbers of events with larger degree >= k in the two tens, the eleven, all 31"""
import sys,pickle,time,resource; import numpy as np, clarabel as cl; from scipy import sparse
inp,out,thr,mode=sys.argv[1:5]; o=[a.split('=',1) for a in sys.argv[5:]]; d=pickle.load(open(inp,'rb')); E,P,G,sizes,diag,off,keep,n=[d[k] for k in ('E','P','G','sizes','diag','off','keep','n')]
def vec(f):
    v=np.zeros(n)
    for i,w in f.items(): v[i]+=float(w)
    return v
one=np.zeros(n); one[0]=1; F={k:vec(f) for k,f in d['f'].items()}; Z=np.zeros(n); CL={k:vec(f) for k,f in d['cls'].items()}
env=dict(t=lambda k:F.get(('ten',k),Z),l=lambda k:F.get(('eleven',k),Z),x=lambda k:F.get(('ten',k),Z)+F.get(('eleven',k),Z),lt=lambda k:F.get(('low ten',k),Z),ll=lambda k:F.get(('low eleven',k),Z),low=lambda k:F.get(('low ten',k),Z)+F.get(('low eleven',k),Z),one=one,c=lambda a,b,s=10:CL.get(((10,10,11) if s==10 else (11,10,10),(a,b)),Z))
rows=[eval(v,env) for k,v in o if k=='row']; eqs=[eval(v,env) for k,v in o if k=='eq']; opt={k:v for k,v in o if k not in('row','eq')}
mx=lambda a:np.maximum(1,abs(a).max(axis=1).toarray().ravel())
eg=1/mx(E)[keep]; P=sparse.vstack([P]+[sparse.csr_matrix(r) for r in rows]).tocsr(); pp=1/mx(P); gb=1/np.maximum(1,np.maximum.reduceat(mx(G),off)/16); tri=sizes*(sizes+1)//2; gg=np.repeat(gb,tri); hh=np.where(diag,1.0,2**.5)*gg
EE=sparse.diags(eg)@E[keep]
if eqs: EE=sparse.vstack([EE]+[sparse.csr_matrix(r) for r in eqs])
A=sparse.vstack([EE,-sparse.diags(pp)@P,-sparse.diags(hh)@G],format='csc'); A.eliminate_zeros(); rhs=-A[:,[0]].toarray().ravel(); K=A[:,1:]; ne,nn=EE.shape[0],P.shape[0]
if mode=='shift': K=sparse.hstack([K,sparse.csc_matrix(-np.concatenate([np.zeros(ne),pp,diag*gg])[:,None])],format='csc'); c=np.zeros(n); c[-1]=1
else:
    c=eval(mode[4:],env)*(1 if mode[:3]=='min' else -1); c0=c[0]; c=c[1:].copy(); eps=float(opt.get('eps','1e-8')); rhs[ne:ne+nn]+=eps; rhs[ne+nn:]+=eps*diag*gg
S=cl.DefaultSettings(); S.direct_solve_method='faer'; S.max_threads=int(thr); S.static_regularization_constant=1e-8; S.dynamic_regularization_delta=2e-7; S.max_step_fraction=.96; S.iterative_refinement_stop_ratio=1.1; S.iterative_refinement_max_iter=25; S.tol_gap_abs=S.tol_feas=float(opt.get('tol','1e-8')); S.max_iter=int(opt.get('its','90')); S.time_limit=float(opt.get('time','inf'))
t=time.time(); r=cl.DefaultSolver(sparse.csc_matrix((K.shape[1],)*2),c,K,rhs,[cl.ZeroConeT(ne),cl.NonnegativeConeT(nn)]+[cl.PSDTriangleConeT(int(k)) for k in sizes],S).solve(); x=np.array([1.0,*r.x[:n-1]])
print(inp,mode,o,r.status,'value','%.6g'%(r.x[-1] if mode=='shift' else (float(np.dot(c,r.x))+c0)*(1 if mode[:3]=='min' else -1)),'dual','%.6g'%(r.obj_val_dual if mode=='shift' else (r.obj_val_dual+c0)*(1 if mode[:3]=='min' else -1)),'res %.0e %.0e'%(r.r_prim,r.r_dual),r.iterations,'iterations %.0fs'%(time.time()-t),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB')
print('  larger degree >= k, tens / eleven:',{k:(round(float(env['t'](k)@x),3),round(float(env['l'](k)@x),3)) for k in range(3,12) if env['x'](k).any()},' smaller <= k:',{k:(round(float(env['lt'](k)@x),3),round(float(env['ll'](k)@x),3)) for k in range(1,6) if env['low'](k).any()})
for s_ in ((10,10,11),(11,10,10)): print('  classes from',s_[0],{k[1]:round(float(v@x),2) for k,v in CL.items() if k[0]==s_ and v@x>.05})
if out!='-': np.savez(out,x=x,z=np.array(r.z),status=str(r.status))
