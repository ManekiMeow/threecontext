"""Independent numpy version of the smooth rule (theta file of rule3) for contexts of any size."""
import numpy as np
def basis4(a,b,c,d):
    x=[3./a-1,(b-3.3)/2,(c-3.3)/2,(d-3.3)/2]; return np.array([x[0]**e*x[1]**f*x[2]**g*x[3]**h for e in range(4) for f in range(4-e) for g in range(4-e-f) for h in range(4-e-f-g)])
def basis2(a,b):
    a,b=min(a,b),max(a,b); x,y=(a-3)/2,(b-3.5)/2; o=[x**e*y**f for e in range(4) for f in range(4-e)]; o[9]=float(a==1); return np.array(o)
def cls(b,c):
    b,c=min(b,c),max(b,c)
    if b==0: return {1:0,2:1}.get(c,2 if c==3 else 3)
    if b==1: return {1:4,2:5,3:6}.get(c,7)
    return 8 if b+c==4 else 9
class Rule:
    def __init__(s,fn): q=np.array([float(x) for x in open(fn)]); s.Y,s.Q,s.P,s.S,s.B=q[:35],q[35:70],q[70:105],q[105:115],q[115:125]
    def mats(s,H,CC):
        n=len(H); ctx=np.zeros(n,int)
        for x,X in enumerate(CC): ctx[X]=x
        dg=np.array([[H[v,CC[y]].sum() for y in range(3)] for v in range(n)]); ty=lambda v,y: (dg[v,y],dg[v,3-y-ctx[v]]); M=[]; L=np.zeros((n,n))
        for x,X in enumerate(CC):
            m=np.zeros((len(X),len(X))); pos={i:k for k,i in enumerate(X)}
            for v in range(n):
                if ctx[v]==x: continue
                S=[i for i in X if H[v,i]]; tv=ty(v,x); yy={i:s.Y@basis4(*tv,*ty(i,ctx[v])) for i in S}; qq={i:s.Q@basis4(*tv,*ty(i,ctx[v])) for i in S}
                for j in S:
                    for i in S: m[pos[j],pos[i]]+=yy[j]*qq[i]
                    ti=ty(j,ctx[v]); L[v,j]=s.P@basis4(*tv,*ti)-s.P@basis4(*ti,*tv)
            for i in X:
                a,b=[dg[i,y] for y in range(3) if y!=x]; m[pos[i],pos[i]]+=s.S@basis2(a,b)
                for j in X:
                    if j!=i:
                        c=[int((H[i,CC[y]]*H[j,CC[y]]).sum()) for y in range(3) if y!=x]
                        if sum(c): m[pos[j],pos[i]]+=s.B[cls(*c)]
            M.append(m)
        return M,L
def zvals(H,CC,M,L):
    n=len(H); z=np.zeros(n); R={}
    for X,m in zip(CC,M):
        z[X]+=(m**2).sum(0)
        for v in range(n):
            if v in set(X): continue
            k=[t for t,i in enumerate(X) if H[v,i]]; B=m[np.ix_(k,k)]; l=L[v,X[k]]; N=np.linalg.inv(B.T@B); one=np.ones(len(k)); a=N@one; b=N@l/2; r=(1+b.sum())/a.sum()*a-b; z[v]-=((B@r)**2).sum()+l@r; R[v,X[0]]=r
    return z
