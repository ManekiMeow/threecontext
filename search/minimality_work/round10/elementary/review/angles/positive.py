"""Pointwise form of the conditions on true paradoxes (H33 and complex blow-ups of it, contexts of 11 or more events; read-only use of search/pair_intersection.py for the vectors).
No paradox with contexts of ten events is known, so only the statements that do not count to ten are meaningful here:
one root i or one pair i,j at a time, the smallest value over all roots and pairs is printed (it must be >= 0 up to rounding), and the entries of the 6x6 Gram matrix of pencil.py:91."""
import sys; sys.dont_write_bytecode=True; sys.path[:0]=['/home/user/threecontext/search','/home/user/threecontext/search/minimality_work/round3/verify-d20']
import numpy as np; from itertools import permutations; from rlz import blow,edges_between,h33
def ev(M): return np.linalg.eigvalsh((M+M.conj().T)/2)[0]
def run(R):
    V=R.V; G=V.conj().T@V; s=V.conj().T@R.psi; V=V*(s/abs(s))[None,:]; G=V.conj().T@V; psi=R.psi; n=V.shape[1]; I=[list(map(int,x)) for x in R.I]; p=np.abs(s)**2; adj=(abs(G)>1e-10)&~np.eye(n,dtype=bool)
    P=[V[:,c]@V[:,c].conj().T for c in I]; F=sum(P); low={}; dev=0.0; tri=max((adj[np.ix_(I[0],I[1])].astype(int)@adj[np.ix_(I[1],I[2])].astype(int)*adj[np.ix_(I[0],I[2])]).ravel())
    def pos(k,v): low[k]=min(low.get(k,9e9),float(v))
    ph=np.eye(len(psi))-np.outer(psi,psi.conj()); top=np.linalg.eigvalsh(ph@F@ph)[-1]
    for A,B,C in permutations(range(3)):
        for i in I[A]:
            g=V[:,i]; u=P[B]@g; v=P[C]@g; q,r=np.vdot(u,u).real,np.vdot(v,v).real; t=10*p[i]; NB=[y for y in I[B] if adj[i,y]]; NC=[y for y in I[C] if adj[i,y]]; m,l=10*p[NB].sum(),10*p[NC].sum()
            pos('65: qB qC',q*r); pos('65: 1-qB-qC',1-q-r); pos('62: mB qB - t',m*q-t); pos('62: (1-qB-qC)(10-mB-mC)-t',(1-q-r)*(10-m-l)-t); pos('10|N|-9m',10*len(NB)-9*m)
            a=u-P[A]@u; b=v-P[A]@v; X=np.array([a,b]); W=(X.conj()@X.T).real; pos('143: lowest eigenvalue',ev(W)); K=np.vdot(P[A]@u,P[A]@u).real; U=np.vdot(P[A]@u,P[A]@v).real; dev=max(dev,abs(W-np.array([[q-K,-U],[-U,r-np.vdot(P[A]@v,P[A]@v).real]])).max())
            z,w=P[C]@u,P[B]@v; X=np.array([u,v,g-u-v,z,w,np.sqrt(10*t)*psi]); M=(X.conj()@X.T).real; h,k,x=np.vdot(z,z).real,np.vdot(w,w).real,np.vdot(z,w).real
            E=np.array([[q,0,0,h,0,t],[0,r,0,0,k,t],[0,0,1-q-r,-h,-k,-t],[h,0,-h,h,x,t],[0,k,-k,x,k,t],[t,t,-t,t,t,10*t]]); dev=max(dev,abs(M-E).max()); pos('91: lowest eigenvalue of the 6x6 matrix of the formula',ev(E))
            c=V[:,NC]@np.sqrt(p[NC]); X=np.array([z,t*z,np.sqrt(10*t)*(psi-c)]); M=(X.conj()@X.T).real; E=np.array([[h,t*h,t],[t*h,t*t*h,t*t],[t,t*t,10*t-t*l]]); dev=max(dev,abs(M-E).max()); pos('94: lowest eigenvalue of the 3x3 matrix of the formula',ev(E))
            X=np.array([g,u,v]); S=X.conj()@X.T; J=np.outer(X.conj()@psi,(X.conj()@psi).conj()); FF=X.conj()@F@X.T; H=np.vdot(z,z).real
            KK=np.vdot(P[A]@v,P[A]@v).real; E0=np.array([[1,q,r],[q,q,0],[r,0,r]]); E1=np.array([[1+q+r,2*q,2*r],[2*q,q+K+h,U],[2*r,U,r+KK+k]]); dev=max(dev,abs(S.real-E0).max(),abs(FF.real-E1).max(),abs(J-p[i]).max()); pos('145: lowest eigenvalue with the true norm of F off psi',ev(top*(E0-p[i])+3*p[i]-E1))
            for J_,X_ in ((I[A],(B,C)),(I[B],(C,))):
                for j in J_:
                    if j==i or adj[i,j]: continue
                    for Y in X_: pos('112,114: 1-4|<g_j|P|g_i>|^2',1-4*abs(np.vdot(V[:,j],P[Y]@g))**2)
                    if J_ is I[A]:
                        T=[y for y in I[B] if adj[i,y] and adj[j,y]]
                        if len(T)>1:
                            x_=V[:,T].conj().T@g; y_=V[:,T].conj().T@V[:,j]; Z=np.sum(abs(x_*y_)**2)-abs(np.vdot(x_,y_))**2
                            for s_ in (1,-1): pos('55: |P_T(f_i+-f_j)|^2/(p_i+p_j) - 2(Z-Y)',np.sum(abs(np.sqrt(p[i])*x_+s_*np.sqrt(p[j])*y_)**2)/(p[i]+p[j])-2*Z)
    print('\n==',R.name,[len(x) for x in I],'dimension',len(psi),'triangles',int(tri),'complex' if abs(np.imag(G)).max()>1e-9 else 'real','largest p %.4f'%p.max(),'norm of F off psi %.4f'%top,'largest deviation from the entry formulas %.1e'%dev)
    for k,v in low.items(): print('   %-62s smallest value %+.2e'%(k,v))
H=h33(); run(H); e=edges_between(H,0,1); R=blow(H,*e[0],a=.6*np.exp(.7j),c=.8*np.exp(-.4j),ph=(np.exp(1.1j),np.exp(.3j))); run(R); e=edges_between(R,1,2); R2=blow(R,*e[3],a=.5*np.exp(.2j),c=.7*np.exp(.9j),ph=(np.exp(-.6j),1)); run(R2); e=edges_between(R2,0,2); run(blow(R2,*e[5],a=.75*np.exp(2j),c=.66,ph=(1,np.exp(1.9j))))
