"""Exploration: structure of the dual solution in the vectors psi, f_0,f_1,f_2,f_6, A_3,A_4,A_5, T_3,T_4,T_5."""
from single import *
np.set_printoptions(precision=4,suppress=True,linewidth=180)
AT=rows+[A_(j) for j in (3,4,5)]+[Tj(j) for j in (3,4,5)]
for name,ed,free in (('only 3',((6,3),),()),('3 and 4',((6,3),(6,4)),((6,5),))):
    for a0 in (1.65,):
        r,d,z=meas([AT],a0,ed,free,dual=True); M=np.array(d[0]); print(name,'a0',a0,'mu',r,'e,v,c,t6',np.round(z,4),'dual of K7 and of e+t6>=3',d[1],d[2]); print('eigenvalues of M',np.linalg.eigvalsh(M))
        S=M[:8,:8].copy()
        for k in range(3):
            q=M[8+k,8+k]; w=M[8+k,:8]; S-=np.outer(w,w)/q; print('T_%d: coefficient'%(k+3),round(q,4),' h_j (psi,f0,f1,f2,f6) =',-2*w[:5]/q,' A part',2*w[5:8]/q)
        print('S on psi,f0,f1,f2,f6,A3,A4,A5'); print(S); w,U=np.linalg.eigh(S); print('eigenvalues of S',w)
        for i in range(8):
            if w[i]>1e-4: print('   %.4f *'%w[i],U[:,i]/U[0,i])
