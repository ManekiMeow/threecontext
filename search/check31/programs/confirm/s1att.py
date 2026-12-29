"""Attack on S1 by ascent over triples of subspaces of dimensions 9, 9, 10 (real), without using the proof."""
import sys,time,numpy as np
rng=np.random.default_rng(int(sys.argv[1])); T=float(sys.argv[2])
def orth(M): return np.linalg.qr(M)[0]
def proj(Q): return Q@Q.T
def ascend(n,f,its=400,lr=0.3):
    Q=[orth(rng.normal(size=(n,k))) for k in (9,9,10)]; val=-9e9; M=[np.zeros_like(q) for q in Q]
    v,G=f([proj(q) for q in Q])
    for it in range(its):
        D=[(np.eye(n)-proj(q))@(g+g.T)@q for q,g in zip(Q,G)]; ok=False
        for _ in range(12):
            Qn=[orth(q+lr*d) for q,d in zip(Q,D)]; vn,Gn=f([proj(q) for q in Qn])
            if vn>v+1e-12: ok=True; break
            lr*=.5
        if not ok: break
        Q,v,G=Qn,vn,Gn; lr=min(lr*1.6,50)
    return v,Q
def eigsum(top,low):
    def f(P):
        S=2*sum(P)-3*np.eye(P[0].shape[0]); w,V=np.linalg.eigh(S); idx=list(range(low))+list(range(len(w)-top,len(w))); G=V[:,idx]@V[:,idx].T
        return w[idx].sum(),[2*G]*3
    return f
t0=time.time(); out={}
# claims in the kept dimension d': (ii) d'=19: s_max + four smallest <= -1 ; (iii) d'=18: v1+v2 >= x-1  <=> -(v1+v2) - s_min ... ; (iv) d'=17
def comb(coef_top,coef_low):
    def f(P):
        S=2*sum(P)-3*np.eye(P[0].shape[0]); w,V=np.linalg.eigh(S); n=len(w); c=np.zeros(n); c[:len(coef_low)]=coef_low; c[n-len(coef_top):]=coef_top[::-1]
        return c@w,[2*(V*c)@V.T]*3
    return f
tests={'(i) d=19: largest value of the smallest eigenvalue (claim <= -1)':(19,comb([],[1])),
 '(ii) d=19: s1+(four smallest) (claim <= -1)':(19,comb([1],[1,1,1,1])),
 '(iii) d=18: -(s1+s2) (claim <= -2)':(18,comb([-1,-1],[])),
 '(iv) d=17: -(s1+..+s4) (claim <= -4)':(17,comb([-1]*4,[]))}
for k,(n,f) in tests.items():
    b=-9e9; c=0; t1=time.time()
    while time.time()-t1<T*0.08: v,_=ascend(n,f,its=300); b=max(b,v); c+=1
    print(k,'largest found',round(b,7),'starts',c,flush=True)
def words(P): return P[0]@P[1]@P[2]
def pen(P,rho):
    a,b,c=P; e=np.trace(a@b@c)+1; g=-2*rho*e
    return -rho*e*e,[g*(b@c),g*(c@a),g*(a@b)],e
def poly(co):
    def h(S,F):  # tr F p(S), gradient wrt the common sum F (S=2F-3)
        w,V=np.linalg.eigh(F); s=2*w-3; p=np.polyval(co[::-1],s); dp=np.polyval(np.polyder(np.array(co[::-1])),s)*2; return (w*p).sum(),(V*(p+w*dp))@V.T
    return h
def goal(name):
    def f(P,rho):
        F=sum(P); 
        if name=='F':
            w,V=np.linalg.eigh(F); v,G=w[-1],np.outer(V[:,-1],V[:,-1]); G=[G]*3
        elif name=='Q': v=6+2*(np.trace(P[0]@P[1])+np.trace(P[0]@P[2])+np.trace(P[1]@P[2])); G=[2*(P[1]+P[2]),2*(P[0]+P[2]),2*(P[0]+P[1])]
        else: v,g=poly({'P':[0,53,0,-170,-43,151,50],'R':[0,29,0,-100,-1,84,25]}[name])(None,F); G=[g]*3
        pv,pg,e=pen(P,rho); return v+pv,[x+y for x,y in zip(G,pg)],v,e
    return f
for name,claim,sc in (('F',2.05,1),('Q',22,1),('P',164,10),('R',148,10)):
    b=(-9e9,0); c=0; t1=time.time(); g=goal(name)
    while time.time()-t1<T*0.17:
        n=int(rng.integers(19,24)); last=[None]
        Q=None
        for rho in (3*sc,30*sc,300*sc,3000*sc):
            def f(P): r=g(P,rho); last[0]=r; return r[0],r[1]
            if Q is None: v,Q=ascend(n,f,its=300)
            else:
                # continue from Q
                v,G=f([proj(q) for q in Q]); lr=.05/rho
                for it in range(400):
                    D=[(np.eye(n)-proj(q))@(h+h.T)@q for q,h in zip(Q,G)]; ok=False
                    for _ in range(14):
                        Qn=[orth(q+lr*d) for q,d in zip(Q,D)]; vn,Gn=f([proj(q) for q in Qn])
                        if vn>v+1e-12: ok=True; break
                        lr*=.5
                    if not ok: break
                    Q,v,G=Qn,vn,Gn; lr*=1.8
        r=g([proj(q) for q in Q],rho); c+=1
        if abs(r[3])<2e-3 and r[0]>b[0]: b=(r[0],r[2],r[3])
    print(name,'claim <=',claim,'largest found (penalized, value, tr abc+1)',b,'starts',c,flush=True)
