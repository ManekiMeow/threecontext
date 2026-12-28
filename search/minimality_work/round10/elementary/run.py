"""solve a stored problem. usage: run.py IN.pkl OUT.npz THREADS [its=] [key=value settings of the solver] [colscale=1]"""
import sys,pickle,time,resource; import numpy as np, clarabel; from scipy import sparse
inp,out,thr=sys.argv[1:4]; o=dict(a.split('=') for a in sys.argv[4:]); d=pickle.load(open(inp,'rb')); A=d['A'].tocsc(); n=A.shape[1]; cones=[clarabel.ZeroConeT(d['ncone'][0]),clarabel.NonnegativeConeT(d['ncone'][1])]+[clarabel.PSDTriangleConeT(int(k)) for k in d['ncone'][2]]; st=clarabel.DefaultSettings(); st.verbose=True; st.max_threads=int(thr)
S=dict(direct_solve_method='faer',static_regularization_constant=1e-8,dynamic_regularization_delta=2e-7,iterative_refinement_stop_ratio=1.1,iterative_refinement_max_iter=25,tol_gap_abs=1e-10,tol_feas=1e-10,max_step_fraction=.96,max_iter=110); cs=int(o.pop('colscale',0))
for k,v in o.items(): S[k]=type(S.get(k,getattr(st,k)))(eval(v)) if not isinstance(getattr(st,k),str) else v
for k,v in S.items(): setattr(st,k,v)
cn=np.sqrt(np.asarray(A.multiply(A).sum(axis=0)).ravel()); rn=np.sqrt(np.asarray(A.multiply(A).sum(axis=1)).ravel()); print('column norms',np.percentile(cn,[0,1,50,99,100]),'zero',int((cn==0).sum()),'row norms',np.percentile(rn,[0,1,50,99,100]),'zero',int((rn==0).sum()),flush=True)
w=np.ones(n)
if cs: w=1/np.maximum(cn,1e-3); A=(A@sparse.diags(w)).tocsc()
t=time.time(); r=clarabel.DefaultSolver(sparse.csc_matrix((n,n)),d['c']*w,A,d['rhs'],cones,st).solve(); x=np.array(r.x)*w; print('shift %.4e %s res %.0e %.0e %d iterations %.0fs'%(x[d['n']],r.status,r.r_prim,r.r_dual,r.iterations,time.time()-t),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB',flush=True); np.savez(out,x=x,z=np.array(r.z),shift=x[d['n']])
