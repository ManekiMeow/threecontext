"""Pair by pair: for every same-context pair type t the averages that enter the rows of this part are compared with the variables that names.py assigns to t.
Direct averages over the pairs (g_i,g_j) of type t (six orders of the contexts, weight 1/540) of
  1, 10 p_i, |b|^2, |c|^2, Re conj(b) c, Re conj(b) x, Re conj(c) x, |x|^2   with b=<g_j|B g_i>, c=<g_j|C g_i>, x=<g_j|4E^2 g_i>, and
  10 Re <f_j|B f_i>, 10 Re <f_j|C f_i>, 10 Re <C f_j|B f_i>, 10 Re <B f_j|C f_i>, 100 p_i p_j.
usage: pertype.py SECONDS [FIRST | missing]    graphs FIRST, FIRST+1, ... of pool.pkl; missing: the types that no graph of pool.pkl contains, planted in triangle-free graphs
       that need not be maximal; pertype.py 0 total merges the results"""
import time; t0=time.time()
from names import *; import pickle,random; from itertools import permutations; from graphs import MASK,PAIRS,pc,matrix
LIM=float(sys.argv[1]); mode=[a for a in sys.argv[2:] if not a.isdigit()]; first=int(([a for a in sys.argv[2:] if a.isdigit()]+[0])[0]); pool=pickle.load(open(W0+'/words/pool.pkl','rb')); SAMESET=set(SAME)
IDS={q:i for q,i in ids.items() if isinstance(q,tuple) and q[0:1]!=('moment',)}
def forms(t):
    (k,b,c),(rep,f,x)=lab(t),TYPE[t]; n=t[2]; m1,m2=n[1][2],n[2][2]; z=ZERO; v=lambda *a:var('four',*a)
    return [var(rep,'r'),var(rep,f),v('norm',(0,k),b) if m1 else z,v('norm',(0,k),c) if m2 else z,v('mix',(0,k)) if m1 and m2 else z,v('path_mix',(0,k),b) if m1 else z,v('path_mix',(0,k),c) if m2 else z,v('path_norm',(0,k))]+column(t)
def direct(cfg):
    F,p,ad=cfg.F,cfg.p,cfg.adj; s=np.sqrt(p); H=F/np.outer(s,s); D=[np.diag((np.arange(30)//10==a).astype(float)) for a in range(3)]; P=[d@H for d in D]; psi=np.where(np.arange(30)<10,s,0).astype(complex); T=2*sum(P)-3*np.eye(30); out={}
    X=H@(T@T)-9*np.outer(H@psi,(H@psi).conj()); G=[H@q for q in P]; HH=lambda a,b:H@P[a]@P[b]
    for a,b,c in permutations(range(3)):
        BC=HH(b,c); CB=HH(c,b); n=[(ad[:,10*y:10*y+10]) for y in (b,c)]
        for i in range(10*a,10*a+10):
            for j in range(10*a,10*a+10):
                if i==j: continue
                t=((0,0),(),((0,0,0),)+tuple((int((m[i]&~m[j]).sum()),int((m[j]&~m[i]).sum()),int((m[i]&m[j]).sum())) for m in n)); u,v,x=G[b][j,i],G[c][j,i],X[j,i]; r=s[i]*s[j]
                w=np.array([1,10*p[i],abs(u)**2,abs(v)**2,(u.conjugate()*v).real,(u.conjugate()*x).real,(v.conjugate()*x).real,abs(x)**2,10*r*u.real,10*r*v.real,10*r*CB[j,i].real,10*r*BC[j,i].real,100*p[i]*p[j]])/540
                out[t]=out.get(t,0)+w
    return out
def plant(t,rnd):
    """triangle-free graph (not nec. maximal) with the pair i=0, j=1 of type t, contexts B=10..19, C=20..29"""
    N=[0]*30
    def add(i,j): N[i]|=1<<j; N[j]|=1<<i
    for a in (1,2):
        x,y,z=t[2][a]; c=rnd.sample(range(10*a,10*a+10),x+y+z)
        for v in c[:x]+c[x+y:]: add(0,v)
        for v in c[x:]: add(1,v)
    P=PAIRS[:]; rnd.shuffle(P)
    for a,b in P:
        if {a,b}&{0,1} or N[a]>>b&1 or N[a]&N[b]: continue
        add(a,b)
    for a in range(3):
        for b in range(a):
            seen=new=1<<10*a
            while new:
                x=0
                while new: l=new&-new; x|=N[l.bit_length()-1]; new^=l
                new=x&(MASK[a]|MASK[b])&~seen; seen|=new
            if pc(seen)<20: return None
    return N
tested={}; dev=0; n=0
def test(cfg):
    global dev,n
    vals,_,_=evalmodel.evaluate(cfg,IDS,M.reps); x=np.zeros(max(ids.values())+1); x[list(vals)]=list(vals.values()); n+=1
    for t,w in direct(cfg).items():
        if t not in SAMESET: continue
        v=np.array([sum(c*x[i] for i,c in f.items()) for f in forms(t)]); e=abs(v-w).max(); assert e<1e-10*(1+abs(w).max()),(t,v,w); dev=max(dev,e); tested[t]=tested.get(t,0)+1
seen=set()
if mode==['total']:
    import glob; S=set().union(*[pickle.load(open(f,'rb')) for f in glob.glob(W0+'/words/pertype_*.pkl')]); left={TYPE[t][0] for t in SAME}-{TYPE[t][0] for t in S}; print('types tested',len(S),'of',len(SAME),'orbits',len({TYPE[t][0] for t in S}),'of',len({TYPE[t][0] for t in SAME}),'never',sorted(left)); sys.exit()
if mode:
    from names import flip,exch
    for N in pool: 
        for i in range(30):
            a=i//10
            for j in range(10*a,10*a+10):
                if i==j: continue
                for b,c in (((a+1)%3,(a+2)%3),((a+2)%3,(a+1)%3)): seen.add(((0,0),(),((0,0,0),)+tuple((pc(N[i]&~N[j]&MASK[y]),pc(N[j]&~N[i]&MASK[y]),pc(N[i]&N[j]&MASK[y])) for y in (b,c))))
    todo=sorted({TYPE[t][0] for t in SAME if t not in seen}); rnd=random.Random(3); print('orbits not in the pool',len(todo),flush=True); bad=[]
    for t in todo:
        if time.time()-t0>LIM: break
        for _ in range(3000):
            N=plant(t,rnd)
            if N is None: continue
            try: cfg=config(rnd.randrange(10**6),a=matrix(N))
            except AssertionError: continue
            break
        else: bad.append(t); continue
        test(cfg); assert t in tested,t
    print('no graph for',bad)
else:
    for k,N in list(enumerate(pool))[first:]:
        if time.time()-t0>LIM: print('next',k); break
        test(config(k,a=matrix(N)))
orb=lambda S:len({TYPE[t][0] for t in S}); print('graphs',n,'types tested',len(tested),'of',len(SAME),'orbits',orb(tested),'of',orb(SAME),'largest deviation %.1e'%dev,'%.0fs'%(time.time()-t0)); pickle.dump(set(tested),open(W0+'/words/pertype_%s.pkl'%('missing' if mode else 'pool%d'%first),'wb'))
