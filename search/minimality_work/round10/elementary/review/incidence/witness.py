"""Direct computation of the witnesses of incidence.py and incidence_projection.py on a formal configuration, compared with every stored row.
Only cfg.F (Gram matrix of the f_i), cfg.p, cfg.adj, cfg.ctx and cfg.P (the projections on coefficient vectors) are used for the witnesses.

  python3 witness.py own FILE.pkl [SEED]      graphs of FILE (written by walk.py or gen.py), every graph once
  python3 witness.py stored FIRST LAST        config(k,file='graphs2.txt'), k=FIRST..LAST-1, and the same k of graphs.txt
  python3 witness.py leaf K ...               config(k,leaf=True) for the given seeds;   python3 witness.py random K ...   config(k)

Notation (as in REPORT.md): <<X>> is the average over the six orders (A,B,C) and the ten events i of A, <<X>>_d the same with the indicator (d_B(i),d_C(i))=d.
Every number printed is a maximum over all rows and configurations of |row - witness|.  Needs columns.pkl (columns.py)."""
import os,sys; os.chdir(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.dont_write_bytecode=True
from bench import *; import time
from itertools import permutations
CLASSES=[(a,b) for a in range(1,10) for b in range(1,10) if a+b<=10 and max(a,b)>1]
def capn(d):
    """num, den with 10 p <= num/den for an event with degrees d; own copy of the table, re-derived in caps.py"""
    a,b=sorted(d); T={(2,2):(25,27),(2,3):(40,39),(2,4):(28,27),(2,5):(40,39),(3,5):(200,189),(4,5):(40,39),(2,6):(25,27),(3,6):(25,27),(2,7):(20,27),(3,7):(2,3),(2,8):(14,27),(4,6):(50,69),(5,5):(20,27)}
    return ((80,297) if b==9 else (2,5)) if a==1 else T.get((a,b),(10,9))
class Wit:
    """all averages that occur in the witnesses, for one configuration"""
    def __init__(s,cfg):
        F,p,adj=cfg.F,cfg.p,cfg.adj; n=30; I=np.eye(n,dtype=complex); psi=cfg.psi
        s.S={}            # name -> dict d -> matrix (or number), sums with weight 1/60
        def add(name,d,v):
            t=s.S.setdefault(name,{}); t[d]=t.get(d,0)+np.asarray(v,float)/60
        gram=lambda X,Y=None:np.real(X.conj().T@F@(X if Y is None else Y))
        bra=lambda y,X:F[y]@X/np.sqrt(p[y])                                     # <g_y|X>
        delta=1-9*p
        for perm in permutations(range(3)):
            A,B,C=[list(cfg.ctx[c]) for c in perm]; PA,PB,PC=[cfg.P[c] for c in perm]; FF=PA+PB+PC
            def S(X): return 2*FF@X-3*X-3*np.outer(psi,psi.conj()@F@X) if X.ndim==2 else 2*FF@X-3*X-3*psi*(psi.conj()@F@X)
            Q=lambda X:X-PA@X
            Psi=lambda X:np.outer(psi,psi.conj()@F@X)
            for i in A:
                NB=[y for y in B if adj[i,y]]; NC=[y for y in C if adj[i,y]]; d=(len(NB),len(NC)); sp=np.sqrt(p[i]); f=I[:,i]; g=f/sp
                nB,nC=I[:,NB].sum(1),I[:,NC].sum(1); Bf,Cf=PB@f,PC@f; W=np.array([f,nB,nC,Bf,Cf,PC@nB,PB@nC,PC@Bf,PB@Cf]).T; AW=PA@W
                add('one',d,1); add('p',d,p[i]); add('p2',d,p[i]**2); add('T',d,gram(W)); add('A',d,gram(AW)); add('Ac',d,gram(W-AW)); add('Psi',d,gram(Psi(W))); add('Apsi',d,gram(AW-Psi(W)))
                SW=S(W[:,1:5]); add('SW',d,gram(SW))
                # partners in A, grouped by (min(2,common B), min(2,common C), degrees)
                for j in A:
                    if j==i: continue
                    k=(min(2,int(sum(adj[i,y] and adj[j,y] for y in B))),min(2,int(sum(adj[i,y] and adj[j,y] for y in C))),(int(adj[j,B].sum()),int(adj[j,C].sum())))
                    add(('col',k),d,np.append(np.real(AW.conj().T@F[:,j]),p[j]))
                # columns on B at nonneighbours and neighbours of i
                u,v=PB@g,PC@g; z,w=PC@u,PB@v; U,V=Q(u),Q(v)
                yn=[y for y in B if not adj[i,y]]; col=lambda y:np.array([bra(y,w),np.sqrt(p[i]*p[y]),bra(y,U),bra(y,V),bra(y,z),sum(adj[i,c] and adj[y,c] for c in C)*np.sqrt(p[i]*p[y])])
                K=np.array([col(y) for y in yn]) if yn else np.zeros((0,6)); add('N',d,np.real(K.conj().T@K))
                K5=np.column_stack([K[:,:3],K[:,3]+K[:,4],K[:,5]]); add('N5',d,np.real(K5.conj().T@K5))
                s2=S(S(g)); ent=np.array([bra(y,s2) for y in B]); yy=np.array([bool(adj[i,y]) for y in B])
                add('S2out',d,sum(abs(ent[~yy])**2)); add('dd',d,delta[i]*sum(delta[y] for y in yn)); add('diag',d,np.real(np.vdot(S(g),F@S(g)))-delta[i])
                lin=4*np.array([bra(y,w) for y in B])-9*np.sqrt(p[i]*p[B])-4*np.array([bra(y,U)+bra(y,V)-bra(y,z) for y in B])+np.array([bra(y,g) for y in B]); add('formula1',d,sum(abs(lin-ent)**2))
                # left sides of the matching condition E55
                add('E55l',d,sum(np.real(np.sqrt(p[i])*np.sqrt(p[y])*bra(y,z)) for y in NB)); add('E55r',d,np.real(np.vdot(PC@nB,F@(PC@Bf))))
                # the three Gram tests of incidence.py
                for sg in (1,-1):
                    X,Y=Q(nB+sg*nC),U+sg*V; add(('X',sg),d,[[np.real(np.vdot(X,F@X)),np.real(sp*np.vdot(X,F@Y))],[np.real(sp*np.vdot(X,F@Y)),np.real(np.vdot(Y,F@Y))]])
                Z=np.array([Q(nB+nC),f-p[i]*psi,S(f)]).T; add('three',d,gram(Z))
                # deficit of the neighbourhoods
                for t,(N,Y,l) in enumerate(((NB,B,1),(NC,C,2))):
                    D=sum(delta[y] for y in N); mm=p[N].sum(); q=np.real(np.vdot(W[:,l+2],F@W[:,l+2]))/p[i]
                    add(('D',t),d,D*gram(W[:,[l,l+2]])); add(('Dq',t),d,D*q); add(('comp',t),d,(sum(delta[y] for y in Y if y not in N))*(sum(p[y] for y in Y if y not in N))); add(('Sn',t),d,np.real(np.vdot(S(psi-W[:,l]),F@S(psi-W[:,l]))))
                # words on g_i
                w5=np.array([g,u,v,z,w]).T; aw=PA@w5; add('wA',d,gram(aw-Psi(w5))); add('wAc',d,gram(w5-aw))
                add('pwA',d,p[i]*gram(aw-Psi(w5))); add('pwAc',d,p[i]*gram(w5-aw))
                # incidence sums by double counting: the right-hand sides of E49
                for j in A:
                    k=sum(adj[i,y] and adj[j,y] for y in B)
                    if k: add('dB',d,k*np.real(np.vdot(I[:,j],F@Bf))); add('dC',d,k*np.real(np.vdot(I[:,j],F@Cf))); add('dS',d,k*np.real(np.vdot(S(I[:,j]),F@S(f))))
                for y in yn:
                    k=sum(adj[i,c] and adj[y,c] for c in C)
                    if k: add('da',d,k*np.real(np.vdot(I[:,y],F@Cf))); add('db',d,k*p[i]*p[y]); add('dU',d,k*np.real(np.vdot(I[:,y],F@Q(Bf)))); add('dV',d,k*np.real(np.vdot(I[:,y],F@Q(Cf)))); add('dz',d,k*np.real(np.vdot(I[:,y],F@(PC@Bf))))
        s.deg=set(s.S['one'])
    def __call__(s,name,d=None,shape=None):
        t=s.S.get(name,{}); z=np.zeros(shape) if shape else 0.
        if d is None: return sum(t.values()) if t else z
        return t.get(d,z)
rev=lambda d:d[::-1]
SW9=[0,2,1,4,3,6,5,8,7]
def split(M,row,test):
    """two halves of an equation: the terms whose variable satisfies test, and minus the other terms"""
    a,b={},{}
    for i,c in row.form.items(): (a if test(M.inv.get(i)) else b)[i]=c
    return a,b
class Check:
    def __init__(s,M): s.M=M; s.err=Counter(); s.big=Counter(); s.seen={}; s.cols=pickle.load(open('columns.pkl','rb')) if os.path.exists('columns.pkl') else {}; s.rows={l:M.rows(*l) for l in M.lines() if l[1].startswith('incidence')}; s.fail=[]; s.n=0; s.leaf=0; s.dev=Counter()
    def cmp(s,line,row,x,w,what=None):
        m=np.asarray(s.M.value(row,x)); w=np.asarray(w,float); assert m.shape==w.shape,(line,m.shape,w.shape); sc=max(s.M.scale(row,x),1e-300); e=abs(m-w).max()
        if sc>1e-12: s.seen.setdefault(line,Counter())[what if what is not None else row.index]+=1; s.big[line]=max(s.big[line],abs(m).max())
        s.err[line]=max(s.err[line],e); s.dev[line]=max(s.dev[line],e/(1e-6+sc))
        if e>1e-8*(1+sc): s.fail.append((line,row.index,row.loc.get('h'),e,sc))
    def halves(s,line,row,x,test,l,r):
        """an equation in two halves, each compared with its own expression"""
        f=lambda q:float(sum(c*x[i] for i,c in q.items())); a,b=split(s.M,row,test); e=max(abs(f(a)-l),abs(-f(b)-r)); s.err[line+('halves',)]=max(s.err[line+('halves',)],e); s.big[line+('halves',)]=max(s.big[line+('halves',)],abs(l),abs(r))
        if e>1e-8*(1+s.M.scale(row,x)): s.fail.append((line,'half',row.index,row.loc.get('h'),f(a),l,-f(b),r))
    def run(s,cfg):
        M=s.M; x=M.x(cfg); w=Wit(cfg); s.n+=1; s.leaf+=any(1 in d for d in w.deg); P='incidence.py:apply:'; J='incidence_projection.py:'; kind=lambda v,*k:isinstance(v,tuple) and v[:len(k)]==k
        assert max(abs(w('diag',d)) for d in w.deg)<1e-9 and max(abs(w('formula1',d)) for d in w.deg)<1e-9       # Lemma 1.1 and formula (1), including the edges
        order=[r.loc['h'] for r in s.rows['I',P+'58']]; assert sorted(order)==sorted(CLASSES)                         # E55 and I58 run over G in this order
        for h,r,q in zip(order,s.rows['E',P+'55'],s.rows['I',P+'58']):
            s.cmp(('E',P+'55'),r,x,10*w('E55l',h)-10*w('E55r',h),h); s.halves(('E',P+'55'),r,x,lambda v:not kind(v,'twice'),10*w('E55l',h),10*w('E55r',h)); assert r.loc['h']==h
            s.cmp(('I',P+'58'),q,x,10*w('dd',h)-10*w('S2out',h),h)
        r,=s.rows['G',P+'64']; s.cmp(('G',P+'64'),r,x,10*w('N5'))
        for r in s.rows['G',P+'72']: X=w(('X',r.loc['z'])); s.cmp(('G',P+'72'),r,x,5*np.array([[X[0,0],3*X[0,1]],[3*X[0,1],X[1,1]]]),r.loc['z'])
        r,=s.rows['G',P+'79']; s.cmp(('G',P+'79'),r,x,100*w('three'))
        A,T=w('A'),w('T'); inc=lambda *k:lambda v:kind(v,'four','incA') and v[3:] in k
        r1,r2=s.rows['E',J+'apply:48']; s.cmp(('E',J+'apply:48'),r1,x,10*(A[3,5]-A[1,8]),1); s.cmp(('E',J+'apply:48'),r2,x,10*(A[3,6]-T[6,7]),2)
        s.halves(('E',J+'apply:48'),r1,x,inc((3,5),(4,6)),10*A[3,5],10*A[1,8]); s.halves(('E',J+'apply:48'),r2,x,lambda v:kind(v,'four','incA'),10*A[3,6],10*T[6,7])
        R=s.rows['E',J+'apply:49']; SS=w('SW')
        for r,l,q,t in zip(R,(10*A[1,1],10*A[1,2],10*T[1,5],100*SS[0,0]),(10*w('dB'),10*w('da'),10*w('dC'),100*w('dS')),(1,2,3,4)): s.cmp(('E',J+'apply:49'),r,x,l-q,t)
        s.halves(('E',J+'apply:49'),R[0],x,lambda v:kind(v,'four','incA'),10*A[1,1],10*w('dB')); s.halves(('E',J+'apply:49'),R[1],x,lambda v:kind(v,'four','incA'),10*A[1,2],10*w('da'))
        r,=s.rows['G',J+'apply:54']; s.cmp(('G',J+'apply:54'),r,x,800*w('N'))
        b='build_degree:'
        for r in s.rows['G',J+b+'103']: h=r.loc['h']; s.cmp(('G',J+b+'103'),r,x,100*w('Apsi',h,(9,9)),h)
        for r in s.rows['G',J+b+'104']: h=r.loc['h']; s.cmp(('G',J+b+'104'),r,x,10*w('Ac',h,(9,9))[1:,1:],h)
        for r in s.rows['G',J+b+'102']:
            h=r.loc['h']; n=len(r.form)
            if h not in w.deg: s.cmp(('G',J+b+'102'),r,x,np.zeros((n,n)),h); continue
            cols=s.cols[h]; assert len(cols)==n-9 and len(set(cols))==n-9; G=np.zeros((n,n)); G[:9,:9]=10*w('A',h); part={k[1] for k in w.S if isinstance(k,tuple) and k[0]=='col' and h in w.S[k]}; assert part<=set(cols),(h,part-set(cols))
            for c,k in enumerate(cols,9): v=w(('col',k),h,(10,)); G[:9,c]=G[c,:9]=10*v[:9]; G[c,c]=10*v[9]
            s.cmp(('G',J+b+'102'),r,x,G,h)
        for l in ('124','130','131'):
            for r in s.rows['G' if l!='131' else 'I',J+b+l]:
                h,i=r.loc['h'],r.loc['i']; t=i-1; Y=[i,i+2]; y=[i-1,i+1]; aa,bb=capn(h); T,Ps,S2=w('T',h,(9,9))[np.ix_(Y,Y)],w('Psi',h,(9,9))[np.ix_(Y,Y)],w('SW',h,(4,4))[np.ix_(y,y)]
                if l=='124': s.cmp(('G',J+b+l),r,x,100*(T-Ps-S2),(h,i))
                elif l=='130': D=w(('D',t),h,(2,2)); X=100*bb*(D-S2); X[1,1]=10*aa*w(('Dq',t),h)-100*bb*S2[1,1]; assert (r.loc['aa'],r.loc['bb'])==(aa,bb); s.cmp(('G',J+b+l),r,x,X,(h,i))
                else: s.cmp(('I',J+b+l),r,x,100*(w(('comp',t),h)-w(('Sn',t),h)),(h,i))
        for r in s.rows['G',J+b+'145']:
            h,c=r.loc['h'],r.loc['comp']; aa,bb=capn(h)
            if c: s.cmp(('G',J+b+'145'),r,x,(aa*w('wAc',h,(5,5))-10*bb*w('pwAc',h,(5,5)))[1:,1:],(h,c))
            else: s.cmp(('G',J+b+'145'),r,x,10*aa*w('wA',h,(5,5))-100*bb*w('pwA',h,(5,5)),(h,c))
        return w
    def report(s):
        print('configurations',s.n);
        for l in sorted(s.rows): S=s.seen.get(l,{}); print('%-52s rows %3d  nonzero in some configuration %3d  largest value %9.3g  largest deviation %.1e%s'%(' '.join(l),len(s.rows[l]),len(S),s.big[l],s.err[l],'  halves: size %.3g deviation %.1e'%(s.big[l+('halves',)],s.err[l+('halves',)]) if l+('halves',) in s.err else ''))
        print('failures',len(s.fail),s.fail[:10])
def graphs(argv):
    if argv[0]=='own':
        d=pickle.load(open(argv[1],'rb')); seen=set(); k=int(argv[2]) if len(argv)>2 else 0
        for q,L in d.items():
            for a in L:
                if a.tobytes() in seen: continue
                seen.add(a.tobytes()); k+=1; yield 'own %d'%k,config(k,a=a)
    elif argv[0]=='stored':
        for k in range(int(argv[1]),int(argv[2])):
            for f in ('graphs2.txt','graphs.txt'):
                try: yield f+' %d'%k,config(k,file=f)
                except AssertionError: pass
    else:
        for k in map(int,argv[1:]):
            try: yield argv[0]+' %d'%k,config(k,leaf=True if argv[0]=='leaf' else None)
            except ValueError: print('no graph found for seed',k)
if __name__=='__main__':
    t=time.time(); M=Model(); c=Check(M); D=Counter()
    for name,cfg in graphs(sys.argv[1:]):
        w=c.run(cfg); D.update(w.deg)
        if time.time()-t>float(os.environ.get('LIMIT','95')): print('stopped at',name); break
    c.report(); print('ordered degree classes met',len(D),'of',len(CLASSES),'missing',sorted(set(CLASSES)-set(D)),'configurations with a leaf',c.leaf); pickle.dump(dict(seen=c.seen,n=c.n,leaf=c.leaf,classes=dict(D),err=c.err,big=c.big,fail=c.fail,rows={l:len(v) for l,v in c.rows.items()}),open('seen_%s.pkl'%'_'.join(os.path.basename(a) for a in sys.argv[1:]),'wb')); print('%.0fs'%(time.time()-t))
