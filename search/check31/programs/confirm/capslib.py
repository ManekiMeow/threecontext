"""C2, C3, C4 for an event of the third context facing two tens, started from strictly feasible points of the library"""
import sys,time,json,glob,itertools,numpy as np
sys.path.insert(0,'.'); from marked import *
T=float(sys.argv[1]); rng=np.random.default_rng(int(sys.argv[2])); t0=time.time(); LIB=[]
for f in sorted(glob.glob('lib_*.json')): LIB+=[(np.array([[bool(m>>j&1) for j in range(10)] for m in k]),v) for k,v in json.load(open(f))]
best={}; n=0; count={}
while time.time()-t0<T:
    H,v=LIB[rng.integers(len(LIB))]; H=H if rng.random()<.5 else H.T
    five=[(R,np.nonzero(H[list(R)].sum(0)==0)[0]) for k in (3,4) for R in itertools.combinations(range(10),k)]
    five=[(R,F) for R,F in five if len(F)>=5]
    if not five: count['no (3,5)']=count.get('no (3,5)',0)+1; continue
    four=[x for x in five if len(x[0])==4]; use=four if four and rng.random()<.5 else five
    R0,F=use[rng.integers(len(use))]; C=sorted(rng.choice(F,size=5,replace=False)); g=[[int(i) for i in R0]+[10+int(j) for j in C],list(range(20))]; k=len(R0)
    base=two_red(H); t,up,y,_=base.margin(2e-5)
    x0=base.x(y); G=group_red(H,g); x=np.zeros(G.P.nv); S=g[0]; d=np.array([1.0 if i<10 else -1.0 for i in S]); Z=(np.eye(len(S))-np.outer(d,d)/len(S)); Z*=(1-0)*t*0.4
    # a PSD matrix on N(x) that annihilates d and vanishes on edges (N(x) is independent, so there are none)
    for nm,kk in G.P.ids.items():
        if nm[0] in 'pk': x[kk]=x0[base.P.ids[nm]]
        else:
            tot=x0[base.P.ids[('o',nm[1],nm[2])]]; z=Z[S.index(nm[1]),S.index(nm[2])] if nm[1] in S and nm[2] in S else 0.0
            x[kk]=z if nm[3]==0 else tot-z
    yy=G.N.T@(x-G.x0); assert np.abs(G.x(yy)-x).max()<1e-8; assert min(np.linalg.eigvalsh(b)[0] for b in G.blocks(yy))>0
    for nm in ('p_x','18p+6M'):
        obj=mass(G,0) if nm=='p_x' else pvec(G,R0,6.0,18*mass(G,0)); val,u,_,_=G.maximize(obj,yy,0.0,tol=3e-4); n+=1
        if val>best.get((k,nm),(-9,))[0]: best[k,nm]=(round(float(val),5),round(float(u),5),int(H.sum()))
print('evaluations',n,count); cl={(3,'p_x'):.1056,(4,'p_x'):.1013,(3,'18p+6M'):4,(4,'18p+6M'):4}
for k in sorted(best): print('x with degrees (%d,5)'%k[0],k[1],'claim <',cl[k],'largest found (value, upper bound of its problem, edges)',best[k])
