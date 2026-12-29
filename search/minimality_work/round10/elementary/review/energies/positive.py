"""The pointwise inequalities behind the rows, on true three-context paradoxes (H33 and complex blow-ups; contexts of 11 or more events, so constants that count ten events are not tested here).
For every inequality: the smallest value found (it must be >= 0) and the smallest value relative to its positive part (how close it comes to equality)."""
import sys; sys.path[:0]=['/home/user/threecontext/search/minimality_work/round3/verify-d20','/home/user/threecontext/search']; sys.dont_write_bytecode=True
import numpy as np; from itertools import permutations; import rlz; from pair_intersection import h33,blowup
def data(R):
    s_=R.V.conj().T@R.psi; V=R.V*(s_/abs(s_))[None,:]; G=V.conj().T@V; u=np.real(V.conj().T@R.psi); return G,u,[np.array(list(x)) for x in R.I]
def run(R):
    G,u,I=data(R); n=len(u); p=u*u; t=10*p; dl=1-9*p; A=(abs(G)>1e-9)&~np.eye(n,dtype=bool); assert abs(np.triu(G,1)[A.T&False]).sum()==0 and not ((A.astype(int)@A.astype(int)>0)&A).any()
    for c in I: assert abs(G[:,c]@u[c]-u).max()<1e-9
    H=4*G@G@G-12*G@G+9*G-9*np.outer(u,u); S=2*G@G-3*G-3*np.outer(u,u); assert abs(np.real(np.diag(H))-dl).max()<1e-9
    m={}
    def low(k,v,s): v=float(np.real(v)); a=m.setdefault(k,[1e9,1e9,0]); a[0]=min(a[0],v); a[1]=min(a[1],v/s if s>1e-12 else 1e9); a[2]+=1
    def psd(k,M): low(k,np.linalg.eigvalsh(M)[0],max(np.trace(M).real,1e-9))
    phi=lambda x,y:1/(1/x+1/y+1/(1-x-y))
    for a,b,c in permutations(range(3)):
        X,Y,Z=I[a],I[b],I[c]; PY=lambda x,y:G[np.ix_(x,Y)]@G[np.ix_(Y,y)]; bY=PY(X,X); bZ=G[np.ix_(X,Z)]@G[np.ix_(Z,X)]; w=G[np.ix_(X,Y)]@G[np.ix_(Y,Z)]@G[np.ix_(Z,X)]      # <g_i|P_Y P_Z|g_j>
        for k,i in enumerate(X):
            NY,NZ=Y[A[i,Y]],Z[A[i,Z]]; qY,qZ=(abs(G[i,Y])**2).sum(),(abs(G[i,Z])**2).sum(); x,y=p[NY].sum(),p[NZ].sum(); low('p<=1/9',1/9-p[i],1/9); low('Bessel cap phi(x,y)-p',phi(x,y)-p[i],p[i]); low('1-q_Y-q_Z',1-qY-qZ,1)
            psd('residual Gram (d19:71)',np.array([[1-qY-qZ,-u[i]],[-u[i],1-x-y]])); low('q x - p, neighbours',qY*x-p[i],p[i]); low('q x - p, rest',(1-qY-qZ)*(1-x-y)-p[i],p[i])
            for j in NY:
                e=H[i,j]; low('delta delta-|4E^2|^2 on edges (pc:26)',dl[i]*dl[j]-abs(e)**2,1); psd('pc:18',np.array([[t[i]*dl[j],np.sqrt(t[i]*t[j])*e.real],[np.sqrt(t[i]*t[j])*e.real,t[j]*dl[i]]]))
            # pair_charge:50
            gi=np.zeros(n,complex); gi[i]=1; pY=np.zeros(n,complex); pY[Y]=G[Y,i]; pZ=np.zeros(n,complex); pZ[Z]=G[Z,i]; C=[gi-pY-pZ,pY,pZ]; al=np.array([u@x_ for x_ in C]); Gr=np.array([[np.vdot(x1,G@x2) for x2 in C] for x1 in C])-np.outer(al.conj(),al)
            sx=np.array([2*(G@(G@x1))-3*(G@x1)-3*u*(u@x1) for x1 in C])
            for name,L in (('pc:50 neighbours',NY),('pc:50 rest',Y[~A[i,Y]])): v=sx[:,L]; psd(name,np.real(dl[L].sum()*Gr-v.conj()@v.T))
            for l,j in enumerate(X):
                if i==j: continue
                e=H[i,j]; low('delta delta-|4E^2|^2 in a context (cur:46)',dl[i]*dl[j]-abs(e)**2,1); psd('cur:47',np.array([[t[i]*dl[j],np.sqrt(t[i]*t[j])*e.real],[np.sqrt(t[i]*t[j])*e.real,t[j]*dl[i]]]))
                low('16-90(p+p)+540 path (cur:49)',16-90*(p[i]+p[j])+540*u[i]*u[j]*w[k,l].real,16)
    E=G-1.5*np.eye(n); T=16*(np.trace(G@E@E@E@E).real-3*1.5**4); low('16 tr F E^4 - sum |P_X 4E^2 P_X|^2 (cur:71)',T-sum((abs(H[np.ix_(c,c)])**2).sum() for c in I),T)
    return m
L=[h33()]+[blowup(x) for x in ('point-C','point-B','B-C')]+rlz.extra_realizations(); tot={}
for R in L:
    if min(abs(R.V.conj().T@R.psi))<1e-6: continue
    try: m=run(R)
    except AssertionError as e: print(R.name,'skipped (assertion)'); continue
    print(R.name,[len(x) for x in R.I],'dimension',R.V.shape[0],'complex' if abs(np.imag(R.V.conj().T@R.V)).max()>1e-9 else 'real','smallest',min(m.items(),key=lambda z:z[1][0]))
    for k,v in m.items(): a=tot.setdefault(k,[1e9,1e9,0]); a[0]=min(a[0],v[0]); a[1]=min(a[1],v[1]); a[2]+=v[2]
print(); [print('%-45s smallest %.3e  relative %.3f  cases %d'%(k,*v)) for k,v in tot.items()]; print('all nonnegative' if min(v[0] for v in tot.values())>-1e-9 else 'VIOLATION')
