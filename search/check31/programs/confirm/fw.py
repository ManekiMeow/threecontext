"""Attack on S2, S3, S4a, T1 inside the spectrahedron F(H) of a pair of tens and an arbitrary third projection."""
import sys,time,numpy as np
sys.path.insert(0,'.'); from ipm import *; from gen import *
seed=int(sys.argv[1]); T=float(sys.argv[2]); rng=np.random.default_rng(seed); t0=time.time()
def unpack(R,x):
    P=R.P; K=np.zeros((20,20)); O=np.zeros((20,20))
    for nm,k in P.ids.items():
        if nm[0]=='p': K[nm[1],nm[1]]=x[k]
        elif nm[0]=='k': K[nm[1],nm[2]]=K[nm[2],nm[1]]=x[k]
        else: O[nm[1],nm[2]]=O[nm[2],nm[1]]=x[k]
    return K,O
def data(K,O):
    m=np.diag(K); p,q=m[:10],m[10:]; w=np.sqrt(np.outer(p,q)); X=K[:10,10:]/w; Y=O[:10,10:]/w; Xc=X-np.outer(np.sqrt(p),np.sqrt(q)); return m,w,X,Y,Xc,np.diag(O)/m
def grad(which,K,O):
    m,w,X,Y,Xc,z=data(K,O); GX=np.zeros((10,10)); GY=np.zeros((10,10)); gz=np.zeros(20)
    d2=(X**2).sum()+4*(Y**2).sum()-9; ab=(Xc**2).sum(); Q=2*(3+ab+z.sum()-2)
    if which=='d2': val=-d2; GX=-2*X; GY=-8*Y
    elif which=='cos':
        U,s,V=np.linalg.svd(Xc); val=s[0]; GX=np.outer(U[:,0],V[0])
    elif which=='seven': val=2*((Xc@Xc.T)**2).sum()+z.sum()-2; GX=8*Xc@Xc.T@Xc; gz+=1
    elif which=='Qup':  # Q+2d-22 <= 0
        d=np.sqrt(max(d2,1e-12)); val=Q+2*d-22; GX=4*Xc+2*X/d; GY=8*Y/d; gz+=2
    elif which=='Qlow': val=18+2*d2-Q; GX=4*X-4*Xc; GY=16*Y; gz-=2
    elif which=='cos4': # fourth moment etc: second cosine
        U,s,V=np.linalg.svd(Xc); val=s[1]; GX=np.outer(U[:,1],V[1])
    dp=np.zeros(20); A=GX*X+GY*Y; dp[:10]-=.5*A.sum(1)/m[:10]; dp[10:]-=.5*A.sum(0)/m[10:]; dp-=gz*z/m
    return val,GX/w,GY/w,gz/m,dp,(d2,Q)
def lin(R,which,x):
    K,O=unpack(R,x); val,gk,go,gz,dp,inf=grad(which,K,O); c=np.zeros(R.P.nv)
    for nm,k in R.P.ids.items():
        if nm[0]=='p': c[k]=dp[nm[1]]
        elif nm[0]=='k': c[k]=gk[nm[1],nm[2]-10]
        elif nm[1]==nm[2]: c[k]=gz[nm[1]]
        elif nm[1]<10<=nm[2]: c[k]=go[nm[1],nm[2]-10]
    return val,c
def attack(R,which,y,its=12):
    x=R.x(y); y0=y; val,c=lin(R,which,x)
    for _ in range(its):
        v,u,yn,_=R.maximize(c,y0,-1e-7,tol=1e-5); xn=R.x(yn); best=(val,0)
        for a in np.r_[np.linspace(.05,1,20)]:
            w=lin(R,which,x+a*(xn-x))[0]
            if w>best[0]: best=(w,a)
        if best[0]-val<1e-6: break
        x=x+best[1]*(xn-x); val,c=lin(R,which,x)
    return val
def step(H,lo=3,hi=5):
    if rng.random()<.6: return move(H,rng,lo,hi)
    G=H.copy()
    for _ in range(60):
        i,j=rng.integers(10,size=2)
        if not G[i,j] and G[i].sum()<hi and G[:,j].sum()<hi: G[i,j]=True; return G
        if G[i,j] and G[i].sum()>lo and G[:,j].sum()>lo: G[i,j]=False; return G
    return G
res={}; count=0
claims={'d2':'-d^2 < -1/72 = -0.013889','cos':'< 0.9998','seven':'<= 7','Qup':'<= 0','Qlow':'<= 0'}
while time.time()-t0<T:
    H=mix(rand_bip(rng,int(rng.integers(33,41))),rng,30,3,5); v,_,y,_=two_red(H).margin(2e-5); temp=0.0006; stall=0; goal=rng.choice([0.0001,0.0006,0.0012])
    while v<goal and stall<100 and time.time()-t0<T:
        G=step(H); w,_,yy,_=two_red(G).margin(2e-5)
        if w>v or rng.random()<np.exp((w-v)/temp):
            stall=0 if w>v else stall; H,v,y=G,w,yy
        else: stall+=1
        temp=max(temp*.98,3e-5)
    if v<5e-5: continue
    R=two_red(H); v,_,y,_=R.margin(1e-5); count+=1
    for wh in claims:
        a=attack(R,wh,y)
        if wh not in res or a>res[wh][0]: res[wh]=(round(float(a),6),int(H.sum()),sorted(H.sum(1).tolist()),[int(sum(1<<j for j in range(10) if H[i,j])) for i in range(10)])
print('graphs',count)
for k,v in res.items(): print(k,'claim',claims[k],'| largest found',v)
