"""size of the factorization for a stored model. usage: est.py IN.pkl [maxblock]: blocks larger than maxblock are left out"""
import sys,pickle,resource; import numpy as np, clarabel as cl; from scipy import sparse
d=pickle.load(open(sys.argv[1],'rb')); E,P,G,sizes,keep,off=[d[k] for k in ('E','P','G','sizes','keep','off')]; mb=int(sys.argv[2]) if len(sys.argv)>2 else 10**9
use=np.flatnonzero(sizes<=mb); tri=sizes*(sizes+1)//2; idx=np.concatenate([np.arange(off[i],off[i]+tri[i]) for i in use]); G=G[idx]; sizes=sizes[use]
A=sparse.vstack([E[keep],-P,-G],format='csc'); rhs=-A[:,[0]].toarray().ravel(); K=A[:,1:]; S=cl.DefaultSettings(); S.direct_solve_method='faer'; S.max_threads=1; S.max_iter=0; S.verbose=False
s=cl.DefaultSolver(sparse.csc_matrix((K.shape[1],)*2),np.zeros(K.shape[1]),K,rhs,[cl.ZeroConeT(len(keep)),cl.NonnegativeConeT(P.shape[0])]+[cl.PSDTriangleConeT(int(k)) for k in sizes],S)
i=s.get_info().linsolver; print(sys.argv[1:],'blocks',len(sizes),'nnzA',getattr(i,'nnzA',None),'nnzL %.3g'%getattr(i,'nnzL',float('nan')),i.name,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB',flush=True)
