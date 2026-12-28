"""Plant every pair type that no stored graph contains into a synthetic triangle-free graph (other pairs arbitrary) and compare all rows that belong to this type:
coupled 96,108,110,112,114; curvature 46,47,49,62; d19 43,48,51,52; pair_charge 18,26.     usage: t_plant.py SECONDS PART PARTS"""
from t_types import *; from pool import CAN; import time
def plant(ty,rng,tries=4000):
    (c0,c1),e,n=ty; i=0; j=1 if c1==0 else 10
    for _ in range(tries):
        N=[0]*30
        def E(a,b): N[a]|=1<<b; N[b]|=1<<a
        ban=set(); ok=True
        for c in range(3):
            ev=[y for y in range(10*c,10*c+10) if y not in (i,j)]; rng.shuffle(ev); a,b,m=n[c]; T1,T2,T3=ev[:a],ev[a:a+b],ev[a+b:a+b+m]
            for y in T1+T3: E(i,y)
            for y in T2+T3: E(j,y)
        if e: E(i,j)
        if any(N[a]>>b&1 and N[a]&N[b] for a in range(30) for b in range(a)): return None
        P=[(a,b) for a in range(30) for b in range(a+1,30) if a//10!=b//10 and i not in (a,b) and j not in (a,b)]; w=[rng.random() for _ in range(30)]; s=rng.choice((0,.5,1)); P.sort(key=lambda p:rng.random()+s*(w[p[0]]+w[p[1]]))
        for a,b in P:
            if not N[a]>>b&1 and not N[a]&N[b]: E(a,b)
        A=np.array([[bool(N[u]>>v&1) for v in range(30)] for u in range(30)]); con=True
        for X in range(3):
            for Y in range(X):
                I=list(range(10*X,10*X+10))+list(range(10*Y,10*Y+10)); seen={I[0]}; st=[I[0]]
                while st:
                    v=st.pop()
                    for y in I:
                        if A[v,y] and y not in seen: seen.add(y); st.append(y)
                con&=len(seen)==20
        if con: return A
    return None
def index(M):
    L={}
    for kind,l,key in (('I','d19.py:apply:43','p'),('I','d19.py:apply:48','p'),('I','d19.py:apply:51','p'),('G','d19.py:apply:52','p'),('I','coupled.py:apply:96','p'),('G','coupled.py:apply:108','p'),('I','coupled.py:apply:110','p'),('I','coupled.py:apply:112','p'),('I','coupled.py:apply:114','p'),('I','curvature.py:apply:46','p'),('G','curvature.py:apply:47','p'),('I','curvature.py:apply:49','p'),('G','curvature.py:apply:62','p')):
        for r in M.rows(kind,l): L.setdefault(CAN[parse(r.loc['p'])],defaultdict(list))[l.replace('.py:apply','')].append((parse(r.loc['p']),r))
    return L
def one(M,L,name,A,R,seed):
    C,F=gram(A,np.random.default_rng(seed)); cfg=evalmodel.Config(C,A,F); ids={q:i for q,i in M.ids.items() if q[0:1]!=('moment',)}; vals,freq,miss=evalmodel.evaluate(cfg,ids,M.reps); x=np.zeros(max(M.ids.values())+1); x[list(vals)]=list(vals.values()); x[0]=1; o=O(cfg); G,t,p=o.G,o.t,o.p; re=np.real; H=None; lines=L.get(name,{}); want=defaultdict(lambda:0.0); tys={ty for v in lines.values() for ty,_ in v}; hit=0; cd=lambda d:(capf(d).numerator,capf(d).denominator)
    for kind,ty,i,j,X,Y,Z in triples(o):
        if ty not in tys: continue
        hit+=1; w=1/540 if kind==0 else 1/600; d=o.d(i,Y,Z); e=o.d(j,Y,Z) if kind==0 else o.d(j,X,Z); c,cc=float(capf(d)),float(capf(e)); ti,tj=t[i],t[j]; r=np.sqrt(ti*tj)
        if ty[1]:
            g2=abs(G[i,j])**2; b,h=cd(d)[1],cd(e)[1]; want[ty,'d19:43',0]+=w*b*(c-ti)*g2; want[ty,'d19:43',1]+=w*b*(c-ti)*tj; want[ty,'d19:51',0]+=w*b*h*(c-ti)*(cc-tj); v=np.array([G[j,i],r]); want[ty,'d19:52',0]=want[ty,'d19:52',0]+w*re(np.outer(v.conj(),v))
            if d[0]==2 and 2<=d[1]<=5: l={2:48,3:169,4:75,5:169}[d[1]]; kap={2:Fr(7,48),3:Fr(27,169),4:Fr(11,75),5:Fr(20,169)}[d[1]]; want[ty,'d19:48',0]+=w*9*l*b*g2*(c-ti-float(kap)*(10/9-tj))
            continue
        b,h=cd(d)[1],cd(e)[1]; be=[o.ip(o.g[j],o.P[Q]@o.g[i]) for Q in ((Y,Z) if kind==0 else (Z,))]
        for k,v in enumerate((b*h*(c-ti)*(cc-tj),b*(c-ti)*tj,h*(cc-tj)*ti)): want[ty,'coupled:96',k]+=w*v
        s=[0]+[k+1 for k,z in enumerate(ty[2][1:] if kind==0 else ty[2][2:]) if z[2]]; v=np.array([r]+be)[s]; want[ty,'coupled:108',0]=want[ty,'coupled:108',0]+w*re(np.outer(v.conj(),v)); want[ty,'coupled:110',0]+=w*ti*tj; want[ty,'coupled:112',0]+=w*(1-4*abs(be[0])**2)
        if kind==0:
            want[ty,'coupled:114',0]+=w*(1-4*abs(be[1])**2); hh=o.ip(o.S@o.g[j],o.S@o.g[i]); want[ty,'curvature:46',0]+=w*100*((1-9*p[i])*(1-9*p[j])-abs(hh)**2); want[ty,'curvature:47',0]=want[ty,'curvature:47',0]+w*10*np.array([[ti*(1-9*p[j]),r*re(hh)],[r*re(hh),tj*(1-9*p[i])]])
            for k,(q1,q2) in enumerate(((Y,Z),(Z,Y))): want[ty,'curvature:49',k]+=w*(16-90*(p[i]+p[j])+540*re(o.ip(o.P[q1]@o.f[i],o.P[q2]@o.f[j])))
            s=[0]+[k+1 for k,z in enumerate(ty[2][1:]) if z[2]]+[3]; v=np.array([r]+be+[hh])[s]; want[ty,'curvature:62',0]=want[ty,'curvature:62',0]+10*w*re(np.outer(v.conj(),v))
    for l,rows in lines.items():
        cnt=Counter()
        for ty,row in rows: k=cnt[ty]; cnt[ty]+=1; W=want.get((ty,l,k),None); V=M.value(row,x); R.add(l,W if W is not None else np.zeros_like(V),V,1,(name,k))
    return hit
if __name__=='__main__':
    T,part,parts=float(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]); t0=time.time(); M=Model(); L=index(M); left=sorted(pickle.load(open('pool.pkl','rb'))[2])[part::parts]; R=Report(); rng=random.Random(part); no=[]; done=0
    for name in left:
        if time.time()-t0>T: print('time over, not reached',len(left)-done-len(no)); break
        A=plant(name,rng,400)
        if A is None: no.append(name); continue
        hit=one(M,L,name,A,R,done); assert hit; done+=1
    print('planted',done,'of',len(left),'no graph for',len(no),no[:6],'%.0fs'%(time.time()-t0)); R.show()
