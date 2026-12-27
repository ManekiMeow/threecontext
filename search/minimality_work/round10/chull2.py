"""Averaged dimension-19 model whose common-neighbour statistics are a mixture of genuine triangle-free graphs (coarse column generation).
A positive limit would mean: one linear inequality on common-neighbour counts of triangle-free graphs finishes dimension 19."""
import sys; from fractions import Fraction; from coarse import *; from hull import target_full; from cg import conic2
kind,thr,rounds,secs,seed,level=sys.argv[1],float(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]),int(sys.argv[6]); rnd=random.Random(seed); t0=time.time()
d=pickle.load(open(kind+'.pkl','rb')); P=d['pairs']; inv={i:k for k,i in d['ids'].items()}
def fk(k): g=Gr.__new__(Gr); g.n=[list(r) for r in k]; return g
raw=[Gr([set(x) for x in g[5]]) for g in json.load(open('good.json'))]; mixk=[]
for f,get in (('cg_m',lambda o:o[0]),('cg_s',lambda o:o[0]),('cg2_a',lambda o:o[0]),('cg2_b',lambda o:o[0]),('coarse_A_1',lambda o:o[5]),('coarse_escape_1',lambda o:o[5]),('coarse_escape_2',lambda o:o[5]),('cuts_g4',lambda o:o[1]),('cuts_g12',lambda o:o[1]),('regular_1',lambda o:[q[1] for q in o]),('regular_2',lambda o:[q[1] for q in o]),('reg2_1',lambda o:[q[2] for q in o]),('reg2_2',lambda o:[q[2] for q in o])):
    try: o=pickle.load(open(f+'.pkl','rb'))
    except Exception as e: print('skipped',f,type(e).__name__); continue
    raw+=[fk(k) for k in get(o)]
    if f=='cg2_a': mixk=[k for k,w in zip(o[0],o[1]) if w>.01]
pool,F,FX,seen=[],[],[],set()
U=lambda t:tuple(sorted(t)); XT={}
def xc(*key): return XT.setdefault(key,len(XT))
def extra_cats(k,v):
    """additional statistics of one pair profile: degree types (level 2), joint degree types of the two events (level 3), with common neighbours of same-context pairs (level 4)"""
    o=[]; a,b=U(v[1]),U(v[2]); same=k[0]==(0,0); kd='s' if same else ('e' if k[1] else 'n')
    if level>=2 and same: o.append((('t',a),1.))
    if level>=3: o.append(((kd,)+tuple(sorted((a,b))),1.))
    if level>=4: n=k[2]; o.append((('c',kd)+tuple(sorted((a,b)))+(tuple(sorted((n[1][2],n[2][2]))) if same else (n[2][2],)),1.))
    return o
def extra_graph(g):
    o={}
    for k,x in g.freq().items():
        v=P[k]; same=k[0]==(0,0)
        for key,c in extra_cats(k,v): i=xc(*key); o[i]=o.get(i,0)+x*c
    return o
def add(g):
    c=classes(P,g)
    if c is None: return False
    v=coarse_graph(g); X=extra_graph(g); k=(tuple(np.round(v*2700).astype(int)),tuple(sorted((i,round(x*5400)) for i,x in X.items())))
    if k in seen: return False
    seen.add(k); pool.append(g); F.append(v); FX.append(X); return True
for g in raw: add(g)
mass={}
for b in 'AB':
    q,r=target_full(S+f'runs/d19_{b}.npz',b); iv={i:k for k,i in q['ids'].items()}
    for k,(f,_,_) in q['pairs'].items():
        for i,z in f.items(): mass[iv[i]]=max(mass.get(iv[i],0),0)+z*r[i]*(135 if k[0]==(0,0) else 300)
use={d['ids'][k] for k,m in mass.items() if m>2*thr}|{i for k in mixk for i in classes(P,fk(k))}; print('graphs',len(raw),'allowed and distinct',len(pool),'classes kept',len(use),'setup %.0fs'%(time.time()-t0),flush=True)
prof=lambda key:isinstance(key[0],tuple) and len(key[0])==3 and isinstance(key[0][0],tuple)
present={inv[i][0] for i in use}; zero={i for k,i in d['ids'].items() if prof(k) and k[0] not in present}
def sub(row): return {i:c for i,c in row.items() if c and i not in zero}
eq=[sub(r) for r in d['eq']]; ch=True
while ch:
    ch=False; new=[]
    for r in eq:
        u=[i for i in r if i]
        if len(u)==1 and not r.get(0): zero.add(u[0]); ch=True
        elif u: new.append(r)
    if ch: eq=[sub(r) for r in new]
pos=[]; blocks=[]; seenb=set()
for r in d['pos']:
    r=sub(r)
    if any(r): pos.append(r)
for b in d['blocks']:
    B=[[sub(x) for x in row] for row in b]; keep=[i for i in range(len(B)) if any(B[i][j] for j in range(len(B)))]
    if not keep: continue
    B=[[B[i][j] for j in keep] for i in keep]; key=str(B)
    if key not in seenb: seenb.add(key); (pos.append(B[0][0]) if len(B)==1 else blocks.append(B))
keep=select_equations([{(-1 if i==0 else i):c for i,c in r.items()} for r in eq]); eq=[eq[i] for i in keep]
row=[{} for _ in range(NC+1)]
for k,(f,_,_) in P.items():
    for i,z in f.items():
        if i not in zero: row[cat(k)][i]=row[cat(k)].get(i,0)+z
xrow={}
for k,v in P.items():
    if not v[0]: continue
    for key,c in extra_cats(k,v):
        i=xc(*key); q=xrow.setdefault(i,{})
        for j,z in v[0].items():
            if j not in zero: q[j]=q.get(j,0)+z*c
base=[c for c in range(NC+1) if row[c]]; names={v:k for k,v in CO.items()}; names[EDGE]='edge'
# the two normalizations and the pool sum are dependent: drop one category of each kind
drop={CO['s',1,1],EDGE}; cats=[c for c in base if c not in drop]; print('variables',len({i for r in eq+pos for i in r}),'eq',len(eq),'pos',len(pos),'blocks',len(blocks),'categories',len(cats),'%.0fs'%(time.time()-t0),flush=True)
for it in range(rounds):
    t=time.time(); K=len(pool); link=[{**row[c],**{BASE+g:-F[g][c] for g in range(K) if F[g][c]}} for c in cats]; xi=sorted({i for X in FX for i in X}|{i for i in xrow if xrow[i]}); xl=[{**xrow.get(i,{}),**{BASE+g:-FX[g][i] for g in range(K) if i in FX[g]}} for i in xi]; full=link+[{**{BASE+g:1. for g in range(K)},0:-1.}]+xl; kp=select_equations([{(-1 if i==0 else i):Fraction(c).limit_denominator(10**7) for i,c in r.items()} for r in full]); E=[full[i] for i in kp]+eq
    r,x,ids=conic2(E,pos,blocks,K,120,False); z=np.zeros(len(full)); z[kp]=r.z[:len(kp)]; w=[x[BASE+g] for g in range(K)]; sc=[max(1.,max(map(abs,q.values()))) for q in link]; sx=[max(1.,max(map(abs,q.values()))) for q in xl]; yx={i:z[len(cats)+1+q]/sx[q] for q,i in enumerate(xi)}; y=np.zeros(NC+1)
    for q,c in enumerate(cats): y[c]=z[q]/sc[q]
    z0=z[len(cats)]; val=np.array(F)@y+np.array([sum(x*yx.get(i,0) for i,x in X.items()) for X in FX]); R=coarse_point(d,{i:x.get(i,0.) for i in d['ids'].values() if i in use})
    print(f'level {level} statistics {len(kp)-1} round {it} graphs {K} shift {r.x[-1]:.3e} {r.status} res {r.r_prim:.0e} {r.r_dual:.0e} it {r.iterations} {time.time()-t:.0f}s weights',[(round(v,3),pool[g].low(),round(300*F[g][EDGE])) for g,v in enumerate(w) if v>.02],'edges %.1f irregular %.1f (1,1) %.1f'%(300*R[EDGE],135*(R[CO['s',0,0]]+sum(R[CO[('s',)+q]] for q in SAME if q[1]>1)),135*R[CO['s',1,1]]),'bound z0 %.3e max on pool %.3e'%(z0,val.max()),flush=True)
    pickle.dump((y,z0,float(r.x[-1]),[g.key() for g in pool],w,R),open(f'chull_{kind}_L{level}_{seed}.pkl','wb')); 
    # genuine graphs with a larger value than every pool graph improve the mixture
    new=0; act=[pool[g] for g,v in enumerate(w) if v>1e-3] or pool; top=[pool[g] for g in np.argsort(-val)[:12]]; spread=max(1e-9,float(np.sort(val)[-1]-np.sort(val)[-max(2,K//4)])); CM=max(map(abs,yx.values()),default=0.); best=-9e9
    for q in range(12):
        f=lambda h:-9e3 if classes(P,h) is None else float(coarse_graph(h)@y)+sum(x*yx.get(i,-CM) for i,x in extra_graph(h).items()); src=rnd.choice(top if q%2 else act)
        (v,g),n=anneal(f,src,secs/12,rnd,spread*rnd.choice((.05,.15,.4))); best=max(best,v); new+=add(g)
    print(f'   search best {best:.3e} against pool {val.max():.3e}, added {new}',flush=True)
    if new==0: break
