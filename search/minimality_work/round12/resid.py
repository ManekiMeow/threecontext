"""how well does a stored point satisfy the rows? usage: resid.py MODEL.pkl POINT.npz"""
import sys,pickle; import numpy as np
d=pickle.load(open(sys.argv[1],'rb')); x=np.load(sys.argv[2])['x']; E,P,G,sizes,diag,off=[d[k] for k in('E','P','G','sizes','diag','off')]; mx=lambda a:np.maximum(1,abs(a).max(axis=1).toarray().ravel())
e=(E@x)/mx(E); p=(P@x)/mx(P); g=G@x; low=[]
for m,o in zip(sizes,off):
    Y=np.zeros((m,m)); i=np.tril_indices(m); Y[i]=g[o:o+m*(m+1)//2]; Y=Y+np.tril(Y,-1).T; low.append(np.linalg.eigvalsh(Y)[0]/max(1,abs(Y).max()))
low=np.array(low); print(sys.argv[1:],'largest equation error %.1e'%abs(e).max(),'most negative inequality %.1e'%p.min(),'most negative eigenvalue %.1e'%low.min(),'blocks below -1e-6:',int((low<-1e-6).sum()),'largest |x| %.3f'%abs(x[1:]).max())
