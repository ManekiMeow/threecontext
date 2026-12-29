"""Q <= 22, tr F P(S) <= 164, tr F R(S) <= 148 at ranks 9, 9, 10 and tr(abc') = -1: ascent with an augmented Lagrangian; the values are corrected to first order for the remaining defect."""
import sys,time,numpy as np
sys.argv=['x',sys.argv[1],sys.argv[2]]; T=float(sys.argv[2])
src=open('s1att.py').read().split("t0=time.time(); out={}")[0]; exec(src)
def poly(co,F):
    w,V=np.linalg.eigh(F); s=2*w-3; c=np.array(co[::-1],float); p=np.polyval(c,s); dp=np.polyval(np.polyder(c),s)*2; return (w*p).sum(),(V*(p+w*dp))@V.T
def goal(name,P):
    F=sum(P)
    if name=='F': w,V=np.linalg.eigh(F); return w[-1],[np.outer(V[:,-1],V[:,-1])]*3
    if name=='Q': return 6+2*(np.trace(P[0]@P[1])+np.trace(P[0]@P[2])+np.trace(P[1]@P[2])),[2*(P[1]+P[2]),2*(P[0]+P[2]),2*(P[0]+P[1])]
    v,g=poly({'P':[0,53,0,-170,-43,151,50],'R':[0,29,0,-100,-1,84,25]}[name],F); return v,[g]*3
t0=time.time()
for name,claim,sc in (('F',2.05,1.),('Q',22,3.),('P',164,60.),('R',148,60.)):
    best=(-9e9,); c=0; t1=time.time()
    while time.time()-t1<T/4:
        n=int(rng.integers(19,23)); Q=[orth(rng.normal(size=(n,k))) for k in (9,9,10)]; lam=0.0; rho=3*sc
        for outer in range(14):
            def f(P):
                a,b,cc=P; v,G=goal(name,P); e=np.trace(a@b@cc)+1; k=lam+2*rho*e; return v-lam*e-rho*e*e,[G[0]-k*(b@cc),G[1]-k*(cc@a),G[2]-k*(a@b)],v,e
            r=f([proj(q) for q in Q]); lr=.05/rho
            for it in range(150):
                D=[(np.eye(n)-proj(q))@(h+h.T)@q for q,h in zip(Q,r[1])]; ok=False
                for _ in range(12):
                    Qn=[orth(q+lr*d) for q,d in zip(Q,D)]; rn=f([proj(q) for q in Qn])
                    if rn[0]>r[0]+1e-11: ok=True; break
                    lr*=.5
                if not ok: break
                Q,r=Qn,rn; lr*=1.8
            lam+=2*rho*r[3]; rho*=1.6
            if abs(r[3])<1e-6 and outer>5: break
        c+=1; val=r[2]-lam*r[3]   # value corrected with the multiplier
        if abs(r[3])<5e-3 and val>best[0]: best=(round(float(val),6),round(float(r[2]),6),float(r[3]),n)
    print(name,'claim <=',claim,'| largest found (corrected, raw, defect, dimension)',best,'starts',c,flush=True)
