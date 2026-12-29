import sys,time,json,glob,itertools,numpy as np
sys.path.insert(0,'.')
mode=sys.argv[1]; T=float(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); t0=time.time()
LIB=[]
for f in sorted(glob.glob('lib_*.json')): LIB+=[(np.array([[bool(m>>j&1) for j in range(10)] for m in k]),v) for k,v in json.load(open(f))]
def dual(H): return [H,H.T]
if mode=='struct':
    out=dict(graphs=len(LIB),equal=0,k33=0,k34=0,incl=[],rect=99,r1=99,r2=99,far=0)
    for H,v in LIB:
        M=H.astype(int); inc=0; N2=N3=L2=L3=0
        for G in dual(M):
            C=G@G.T; d=G.sum(1)
            for i,j in itertools.combinations(range(10),2):
                out['equal']+= (G[i]==G[j]).all(); c=C[i,j]
                if c==min(d[i],d[j]): inc+=1
                if c==2: N2+=1; L2+= min(d[i],d[j])==3
                if c==3: N3+=1; L3+= min(d[i],d[j])==3
            for t in itertools.combinations(range(10),3):
                s=(G[list(t)].sum(0)==3).sum(); out['k33']+= s>=3 and G.sum(1).max()<=4 and G.sum(0).max()<=4; out['k34']+= s>=4
            for m in range(1,1024):
                S=[i for i in range(10) if m>>i&1]; nb=(G[S].sum(0)>0).sum()
                if nb<10: out['rect']=min(out['rect'],10-len(S)+nb)
        out['incl'].append(inc)
        if M.sum(0).max()<=4 and M.sum(1).max()<=4: out['r1']=min(out['r1'],3*N2-N3); out['r2']=min(out['r2'],N2+L2-3*L3)
    out['incl']=max(out['incl']); print(out)
if mode=='caps':
    from marked import *
    best={}; n=0
    while time.time()-t0<T:
        H,v=LIB[rng.integers(len(LIB))]; H=H if rng.random()<.5 else H.T
        k=int(rng.integers(3,6)); l=int(rng.choice([5,5,5,3,4])); 
        for _ in range(200):
            R=sorted(rng.choice(10,size=k,replace=False)); free=np.nonzero(H[R].sum(0)==0)[0]
            if len(free)>=l: break
        else: continue
        C=sorted(rng.choice(free,size=l,replace=False)); g=[[int(i) for i in R]+[10+int(j) for j in C],list(range(20))]
        for nm in (['p_x','18p+6M'] if l==5 else ['p_x']):
            r=value(H,g,(lambda Q:mass(Q,0)) if nm=='p_x' else (lambda Q:pvec(Q,R,6.0,18*mass(Q,0)))); n+=1
            if r[0] is not None and r[0]>best.get((k,l,nm),(-9,))[0]: best[k,l,nm]=(round(float(r[0]),5),int(H.sum()))
    print('evaluations',n); 
    cl={(3,5,'p_x'):.1056,(4,5,'p_x'):.1013,(3,5,'18p+6M'):4,(4,5,'18p+6M'):4,(3,3,'p_x'):.1109375,(3,4,'p_x'):.1109375}
    for k in sorted(best): print(k,'claim',cl.get(k),'largest found',best[k])
if mode=='fw':
    import runpy
    src=open('fw.py').read().split("res={}; count=0")[0].replace("seed=int(sys.argv[1]); T=float(sys.argv[2]); rng=np.random.default_rng(seed)","")
    exec(src); res={}; cnt=0; order=rng.permutation(len(LIB)); names=['d2','cos','seven','Qup','Qlow']; q=0
    while time.time()-t0<T:
        H,v=LIB[order[q%len(order)]]; q+=1; R=two_red(H); _,_,y,_=R.margin(1e-5)
        for wh in names:
            if time.time()-t0>T: break
            a=attack(R,wh,y,its=10); cnt+=1
            if wh not in res or a>res[wh][0]: res[wh]=(round(float(a),6),int(H.sum()))
    print('objectives tried',cnt,'graphs',q); print({k:(v,{'d2':'claim < -0.013889','cos':'claim < 0.9998','seven':'claim <= 7','Qup':'claim <= 0','Qlow':'claim <= 0'}[k]) for k,v in res.items()})
