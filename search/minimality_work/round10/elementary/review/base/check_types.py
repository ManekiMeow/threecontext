"""Every pair type of the model on synthetic graphs.  A synthetic graph is any triangle-free tripartite graph on 10+10+10 events that contains a pair of a wanted type and
for which a formal matrix F with the right row sums exists; it need not be maximal and may contain pairs outside the list of the model.  So whole rows need not vanish,
but the partial sum of a row over the variables of one named pair type must be the contribution of the pairs of this type, computed directly from the vectors.
This tests every coefficient of every row of the part "base" (except the rows with moments only) for all 4924 named types with nonzero values.
The averages x are those of evalmodel.py.     usage: check_types.py OUT.pkl SECONDS SEED [first last]    (named types first..last in sorted order; continues OUT.pkl)
       check_types.py summary OUT.pkl ..."""
import time; T0=time.time()
from check_num import *; import random,evalmodel
IDS={q:i for q,i in M.ids.items() if q[0:1]!=('moment',)}
CT=[list(range(10*c,10*c+10)) for c in range(3)]
def build(R,rng,tries=60):
    """graph with a pair (0, j) of type R, events placed at random; a matrix F with row sums p"""
    c,e,n=R; best=None
    for q in range(tries):
        i=0; j=1 if c==(0,0) else 10; a=np.zeros((30,30),bool); free=[[y for y in CT[k] if y not in (i,j)] for k in range(3)]
        for f in free: rng.shuffle(f)
        def edge(x,y): a[x,y]=a[y,x]=True
        if e: edge(i,j)
        for k in range(3):
            for m in (1,2,3):
                for _ in range(n[k][m-1]):
                    y=free[k].pop()
                    if m&1: edge(i,y)
                    if m&2: edge(j,y)
        E_=[(x,y) for x in range(30) for y in range(x+1,30) if x//10!=y//10 and x not in (i,j) and y not in (i,j)]; rng.shuffle(E_)
        w=[rng.random()**rng.choice((0,1,2)) for _ in range(30)]
        if q%3: E_.sort(key=lambda z:rng.random()-w[z[0]]*w[z[1]])
        stop=len(E_) if q%2==0 else rng.randrange(60,len(E_))
        for h,(x,y) in enumerate(E_):
            if (a[x]&a[y]).any(): continue
            lone=not a[x,CT[y//10]].any() or not a[y,CT[x//10]].any()
            if h<stop or lone: edge(x,y)
        try: F=gram(a,np.random.default_rng(rng.randrange(1<<30)))
        except (AssertionError,np.linalg.LinAlgError): continue
        return a,F
    return None
def gram(a,rng,spread=.02):
    while True:
        p=np.concatenate([(lambda x:x/x.sum())(1+spread*rng.normal(size=10)) for _ in range(3)])
        if p.max()<1/9 and p.min()>0: break
    F=np.diag(p).astype(complex)
    for A in range(3):
        for B in range(A):
            I,J=np.nonzero(a[np.ix_(CT[A],CT[B])]); n=len(I); Q=np.zeros((20,n)); Q[I,range(n)]=1; Q[10+J,range(n)]=1; b=np.concatenate([p[CT[A]],p[CT[B]]]); x=.03*(1+rng.normal(size=n))+.03j*rng.normal(size=n); x=x+np.linalg.lstsq(Q,b-Q@x,rcond=None)[0]; assert abs(Q@x-b).max()<1e-12
            for i,j,v in zip(I,J,x): F[10*A+i,10*B+j]=v; F[10*B+j,10*A+i]=np.conj(v)
    return F
# entries of the large Gram blocks as arrays: (type, block, row, column, variable, coefficient)
def blocktable(line):
    P=[]
    for k,r in enumerate(M.rows(*line)):
        n=len(r.form)
        for x in range(n):
            for y in range(x+1):
                for i,c in r.form[x][y].items(): P.append((TYPE[i],k,x,y,i,c))
    return np.array(P,dtype=np.int64)
BT={l:blocktable(('G',l)) for l in ('projections.py:grouped:177','twice_split:arrow:29')}
def blockparts(l,x,types_):
    P=BT[l]; s=np.isin(P[:,0],[tn[t] for t in types_]); P=P[s]; out=defaultdict(float)
    for t,k,a,b,i,c in P: out[TNAME[t],k,a,b]+=c*x[i]
    return out
W177={}; WTW={}
def index():
    for k,r in enumerate(M.rows('G','projections.py:grouped:177')): d,dest=r.loc['d'],r.loc['dest']; W177[d,dest]=(k,{g:5+y for y,g in enumerate(labels177(k,r))})
    R=M.rows('G','twice_split:arrow:29'); x=np.zeros(max(M.ids.values())+1); twice_num(dict(one={}),x)          # fills TAB with the column labels
    for (k,r),d,X,lab in TAB['G','twice_split:arrow:29']: WTW[d,X]=(k,{g:(9 if X==0 else 8)+y for y,g in enumerate(lab)})
def contributions(v,types_,pairs):
    """direct contributions of the pairs of the wanted types to all rows with sums over partners; keys (row, type)"""
    p=v.p; T=10*p; XX=10*np.real(v.F); f=v.V; adj=v.adj; rows=defaultdict(lambda:defaultdict(float)); blk={l:defaultdict(float) for l in BT}; ones={}; nb=lambda i,Y:[y for y in Y if adj[i,y]]; S=lambda L:f[:,L].sum(1) if L else np.zeros(30,complex); re=lambda a,b:10*np.real(v.ip(a,b)); D44=set(classes())
    def lead(o,i):
        if (o,i) not in ones:
            D=[v.ctx[a] for a in o]; SB,SC=S(nb(i,D[1])),S(nb(i,D[2])); PB,PC=v.P[o[1]],v.P[o[2]]; UB,UC=PB@f[:,i],PC@f[:,i]; ones[o,i]=[f[:,i],SB,SC,UB,UC,PC@SB,PB@SC,PC@UB,PB@UC]
        return ones[o,i]
    b177,btw=blk['projections.py:grouped:177'],blk['twice_split:arrow:29']
    for o,D,i,j,dest,t,cl in pairs:
        R=E.rep[t][0]; m=9 if dest==0 else 10; N=1/(60*m); d=tuple(len(nb(i,Y)) for Y in D[1:]); L=lead(o,i); fi,fj=f[:,i],f[:,j]; F6=[v.psi]+L[:5]; PX=[v.P[a] for a in o]
        G6=10*N*v.gram(F6); a6=[re(z,fj)/60 for z in F6]
        for x in range(6):
            rows['173',d,dest,x][R]-=a6[x]
            if dest==0: z=10*N*np.real(v.ip(F6[x],v.psi)); rows['173',d,0,x][R]+=z-10*N*np.real(v.ip(F6[x],fi)); rows['173',d,1,x][R]+=z
            for y in range(6): rows['171',d,x,y][R]+=G6[x,y]*(1 if dest==1 else -1)
        if dest==0:
            for aa,b in ((1,2),(2,1)):
                for u in (False,True): z=L[(2+aa) if u else aa]; rows['188',d,aa,b,u][R]+=re(z,PX[b]@fj)/60-10*N*np.real(v.ip(z,v.psi))
        # blocks of the first root
        for ds in (0,1):
            k,lab=W177[d,ds]
            if dest==0:
                for x in range(5):
                    for y in range(x+1): b177[R,k,x,y]+=G6[x+1,y+1]
            if ds==dest:
                y=lab[t[1],common(t),degree(t,1)]
                for x in range(5): b177[R,k,y,x]+=a6[x+1]
                b177[R,k,y,y]+=T[j]/60
        rev=d[::-1]
        if dest==0 and d<=rev:
            k,lab=WTW[d,0]; y=lab[tuple(min(2,z) for z in common(t)[1:]),degree(t,1)]
            for x in range(9): btw[R,k,y,x]+=re(L[x],fj)/60
            btw[R,k,y,y]+=T[j]/60; yi=lab['i']; btw[R,k,yi,yi]+=G6[1,1]
            for x in range(5):
                btw[R,k,yi,x]+=G6[1,x+1]
                for z in range(x+1): btw[R,k,x,z]+=G6[x+1,z+1]
            for X in ((1,) if d==rev else (1,2)):
                k,_=WTW[d,X]; I=[0,X,3-X,X+2,5-X]
                for x in range(5):
                    for z in range(x+1): btw[R,k,x,z]+=G6[I[x]+1,I[z]+1]
        if dest==1:
            for X,e in ((1,d),(2,rev)):                                           # X = context of j; block of the class e, whose X-th context is that of j
                if e>e[::-1] or X==2 and d==rev: continue
                k,lab=WTW[e,X]; y=lab[bool(adj[i,j]),common(t)[2]]
                for x,z in enumerate((L[0],L[1],L[2],L[3],L[4],L[5],L[6],L[8])): btw[R,k,y,x]+=re(z,fj)/60
                btw[R,k,y,y]+=T[j]/60
                if t[1]:                                                         # |P_Y S_X|^2 = sum over j in X, j ~ i, of <S_X|P_Y f_j>
                    h=re(L[1],PX[2]@fj)/60; k0,_=WTW[e,0]; s=(1,5) if X==1 else (2,6); btw[R,k0,s[1],s[0]]+=h; btw[R,k0,s[1],s[1]]+=h
                    if d==rev: btw[R,k0,6,2]+=h; btw[R,k0,6,6]+=h                    # equal degrees: the same average for the exchanged contexts
                    btw[R,k,5,1]+=h; btw[R,k,5,5]+=h
                    if e!=e[::-1]: k2,_=WTW[e,3-X]; btw[R,k2,6,2]+=h; btw[R,k2,6,6]+=h
                    else: btw[R,k,6,2]+=h; btw[R,k,6,6]+=h
        for q in ((1,2) if dest==0 else (2,)):
            for mask in (1,3):
                for z in cl.get((q,mask),()):
                    w=v.one[z]@fi; val_=[1,T[i],T[z],XX[i,z],re(w,w)]
                    if mask==3: val_+=[XX[j,z],re(w,v.one[z]@fj)]
                    for h,y in enumerate(val_): rows['267',dest,q,d,mask,h][R]-=y/60
        if t[1]:                                                                 # the pair as (i,z): sums over the further event j'
            z=j; w=v.one[z]@fi; base=[1,T[i],T[z],XX[i,z],re(w,w)]
            for ds,q,dd,Y in ((0,1,d,D[0]),(0,2,rev,D[0]),(1,2,rev,D[2])):              # z called context 1 or 2 of i; for dest = 1 the third event lies in the remaining context
                for mask in (1,3):
                    for y in Y:
                        if y==i or bool(adj[y,z])!=(mask==3): continue
                        val_=base+([XX[y,z],re(w,v.one[z]@f[:,y])] if mask==3 else [])
                        for h,s in enumerate(val_): rows['267',ds,q,dd,mask,h][R]+=s/60
    return rows,blk
SMALL=1e-8
def one_graph(a,F,want):
    cfg=evalmodel.Config(CT,a,F); vals,freq,miss=evalmodel.evaluate(cfg,IDS,M.reps); x=np.zeros(max(M.ids.values())+1); x[list(vals)]=list(vals.values()); x[0]=1; v=Vectors(cfg)
    P=[]; present=set()
    for q in v.pairs():
        r=E.rep.get(q[5])
        if r and r[0] in want: P.append(q); present.add(r[0])
    if not present: return present
    ev=lambda g:val(g,x); quick=dict(freq=defaultdict(float),T=defaultdict(float),cell=defaultdict(float),rest=defaultdict(float),far=defaultdict(float),pair={},edge={},diff=defaultdict(float)); p,T=v.p,10*v.p
    for o,D,i,j,dest,t,cl in P:
        N=1/(60*(9 if dest==0 else 10)); fi,fj=v.V[:,i],v.V[:,j]; S=lambda L:v.V[:,L].sum(1)
        if t in M.reps:
            W=[v.psi,fi,fj]+[S(cl[q]) for q in cells(t)]+[sum(v.one[y] for y in cl[b,m1])@(fi if s==0 else fj) for s,b,m1 in projections(t)]; quick['pair'][t]=quick['pair'].get(t,0)+10*N*v.gram(W); quick['freq'][t]+=N
            for s,k in ((0,i),(1,j)): quick['T'][t,s,0]+=N*T[k]; quick['T'][t,s,1]+=N*10*(1-9*p[k])
            for q in cells(t): quick['cell'][t,q,0]+=N*sum(T[y] for y in cl[q]); quick['cell'][t,q,1]+=N*sum(10*(1-9*p[y]) for y in cl[q])
            for b in range(3): r=[y for y in D[b] if y not in (i,j) and not any(y in z for z in cl.values())]; quick['rest'][t,b,0]+=N*sum(T[y] for y in r); quick['rest'][t,b,1]+=N*sum(10*(1-9*p[y]) for y in r)
            if dest==0 and not any(m1==3 for _,m1 in cl): quick['far'][t,0]+=N*10*(1-9*p[i]-p[j]); quick['far'][t,1]+=N*10*(1-9*p[j]-p[i])
        if t[1]: w=v.one[j]@fi; quick['edge'][t]=quick['edge'].get(t,0)+10*N*v.gram([fj,w]); u=fi-w; quick['diff'][t]+=10*N*np.real(v.ip(u,u))
    for t,G in quick['pair'].items():
        for k,r in pairrows(('G','model.py:profile:160'))[t]: note(('G','model.py:profile:160'),k,abs(M.value(r,x)-G).max(),abs(G).max())
        pos={u:k for k,u in enumerate(vectors(t))}; C=cells(t)
        for k,r in pairrows(('I','model.py:profile:130'))[t]: note(('I','model.py:profile:130'),k,abs(ev(r.form)-quick['freq'][t]),quick['freq'][t])
        for s,l in ((0,'model.py:profile:131'),(1,'model.py:profile:132')):
            for (k,r),w in zip(pairrows(('I',l))[t],(quick['T'][t,s,0],quick['T'][t,s,1])): note(('I',l),k,abs(ev(r.form)-w),abs(w))
        for h,(k,r) in enumerate(pairrows(('I','model.py:profile:141'))[t]): w=quick['cell'][t,C[h//2],h%2]; note(('I','model.py:profile:141'),k,abs(ev(r.form)-w),abs(w))
        for h,(k,r) in enumerate(pairrows(('I','model.py:profile:156'))[t]): w=quick['rest'][t,h//2,h%2]; note(('I','model.py:profile:156'),k,abs(ev(r.form)-w),abs(w))
        for h,(k,r) in enumerate(pairrows(('I','projections.py:pair_block:112')).get(t,[])): w=quick['far'][t,h]; note(('I','projections.py:pair_block:112'),k,abs(ev(r.form)-w),abs(w))
        for k,r in pairrows(('E','model.py:profile:159'))[t]:
            s,b=r.loc['i'],r.loc['a']; left=G[0,1+s]; plus=sum(c*x[i] for i,c in r.form.items() if c>0); minus=sum(c*x[i] for i,c in r.form.items() if c<0); right=sum(G[1+s,pos[u]] for u in pos if u[0]=='S' and u[1]==b)+(G[1,2] if t[1] and t[0][1-s]==b else 0)
            note(('E','model.py:profile:159'),k,max(abs(plus-left),abs(minus+right),abs(left-right)),abs(left))
        for l in ('projections.py:identify:104','projections.py:through_cell:265'):
            for k,r in pairrows(('E',l)).get(t,[]): note(('E',l),k,abs(ev(r.form)),max(abs(z*x[i]) for i,z in r.form.items()))
    for t,G in quick['edge'].items():
        for k,r in pairrows(('G','projections.py:edge_energies:274'))[t]: note(('G','projections.py:edge_energies:274'),k,abs(M.value(r,x)-G).max(),abs(G).max())
        for k,r in pairrows(('I','projections.py:edge_energies:275'))[t]: note(('I','projections.py:edge_energies:275'),k,abs(ev(r.form)-quick['diff'][t]),abs(quick['diff'][t]))
    rows,blk=contributions(v,present,P); sel=np.zeros(len(TNAME),bool); sel[[tn[t] for t in present]]=True
    for l,key in (('projections.py:grouped:171',lambda r:('171',r.loc['d'],r.loc['i'],r.loc['j'])),('projections.py:grouped:173',lambda r:('173',r.loc['d'],r.loc['dest'],r.loc['i'])),('projections.py:sum_projections:188',lambda r:('188',r.loc['d'],r.loc['a'],r.loc['b'],r.loc['use_projection'])),('projections.py:through_cell:267',lambda r:('267',r.loc['dest'],r.loc['a'],r.loc['d'],r.loc['mask'],component(r)))):
        tab=table(('E',l)); g=partial(tab,x,sel)
        for k,r in enumerate(tab.rows):
            w=rows.get(key(r),{}); mine=g.get(k,{})
            for t in set(w)|set(mine): note(('E',l),(k,t),abs(w.get(t,0)-mine.get(t,0)),max(abs(w.get(t,0)),abs(mine.get(t,0))))
    for l in BT:
        g=blockparts(l,x,present); w=blk[l]
        for q in set(g)|set(w): note(('G',l),(q[1],q[0]),abs(g.get(q,0)-w.get(q,0)),max(abs(g.get(q,0)),abs(w.get(q,0))))
    # pair part of the link rows
    tab=table(('E','model.py:link:191')); g=partial(tab,x,sel); X=10*np.real(v.F); need={(k,t) for k,m in g.items() for t in m}
    for k,r in enumerate(tab.rows):
        c,e,m,terms,d,ee=[r.loc[z] for z in ('c','edges','m','terms','d','e')]; cell=[(d[h],sum(1<<s for s in (0,1) if (s,h) in ee)) for h in range(2,len(d))]; by=defaultdict(float)
        for o,D,i,j,dest,t,cl in P:
            if t[0]!=c or t[1]!=e: continue
            w=1/(60*(9 if dest==0 else 10))
            for z in terms: w*=len(cl.get(z,()))
            if not w: continue
            L=[[i],[j]]+[cl.get(z,[]) for z in cell]; by[E.rep[t][0]]+=w*(1 if not m else sum(T[y] for y in L[m[0]]) if len(m)==1 else sum(X[y,z] for y in L[m[0]] for z in L[m[1]]))
        mine=g.get(k,{})
        for t in set(by)|set(mine): note(('E','model.py:link:191'),(k,t),abs(-mine.get(t,0)-by.get(t,0)),abs(by.get(t,0)))
    return present
def partial(tab,x,sel):
    s=sel[tab.t]; I,J,V,t=tab.I[s],tab.J[s],tab.V[s],tab.t[s]; out=defaultdict(dict); n=len(TNAME)
    if len(I):
        k=I*n+t; u,inv=np.unique(k,return_inverse=True); a=np.bincount(inv,V*x[J],len(u))
        for q,w in zip(u,a): out[q//n][TNAME[q%n]]=w
    return out
if __name__=='__main__':
    if sys.argv[1]=='summary':
        S={}; cov=set(); fail=set(); ng=0
        for fn in sys.argv[2:]:
            c,b,s,g=pickle.load(open(fn,'rb')); cov|=c; fail|=set(b); ng+=g
            for l,w in s.items(): z=S.setdefault(l,dict(tested=set(),dev=0.,count=0,fail=[])); z['tested']|=w['tested']; z['dev']=max(z['dev'],w['dev']); z['count']+=w['count']; z['fail']+=w['fail']
        print('synthetic graphs',ng,'named types covered',len(cov),'of',len(M.reps),'not covered',len(M.reps-cov),sorted(M.reps-cov)[:3])
        for l in sorted(S):
            single_=not isinstance(next(iter(S[l]['tested'])),tuple); tot=LINES[l] if single_ else {('E','model.py:link:191'):None}.get(l,None)
            if not single_:
                if l[0]=='E': tab=table(l); tot=len({(int(a),int(b)) for a,b in zip(tab.I,tab.t) if b<len(TNAME)-1})
                else: tot=len({(int(a),int(b)) for a,b in BT[l[1]][:,:2] if a<len(TNAME)-1})
            print('%-36s %s with a nonzero value %7d of %7d   comparisons %9d   largest deviation %.1e   failures %d'%(l[0]+' '+l[1],'rows             ' if single_ else 'pairs (row, type)',len(S[l]['tested']),tot,S[l]['count'],S[l]['dev'],len(S[l]['fail'])))
        sys.exit()
    out,T,seed=sys.argv[1],float(sys.argv[2]),int(sys.argv[3]); rng=random.Random(seed); names=sorted(M.reps); lo,hi=(int(sys.argv[4]),int(sys.argv[5])) if len(sys.argv)>5 else (0,len(names)); index(); cov,bad,ng=set(),[],0
    if os.path.exists(out): c,bad,s,ng=pickle.load(open(out,'rb')); cov|=c; STAT.update(s)
    todo=[t for t in names[lo:hi] if t not in cov]; rng.shuffle(todo); print('to do',len(todo),'%.0fs'%(time.time()-T0),flush=True); last=time.time()
    for t in todo:
        if t in cov or t in bad: continue
        if time.time()-T0>T: break
        g=build(t,rng)
        if g is None: bad.append(t); continue
        try: new=one_graph(g[0],g[1],set(names)-cov)
        except AssertionError as ex: print('assertion',t,ex,flush=True); bad.append(t); continue
        assert t in new; cov|=new; ng+=1
        if time.time()-last>60: last=time.time(); pickle.dump((cov,bad,STAT,ng),open(out,'wb')); print('graphs',ng,'covered',len(cov),'without a graph',len(bad),'failures',{l[1]:len(s['fail']) for l,s in STAT.items() if s['fail']},'%.0fs'%(time.time()-T0),flush=True)
    pickle.dump((cov,bad,STAT,ng),open(out,'wb')); print('END graphs',ng,'covered',len(cov),'without a graph',len(bad),bad[:3],'failures',{l[1]:len(s['fail']) for l,s in STAT.items() if s['fail']},'%.0fs'%(time.time()-T0)); import resource; print(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB')
