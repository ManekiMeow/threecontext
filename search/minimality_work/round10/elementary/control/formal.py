"""The elementary model on formal (10,10,10) configurations: a genuine graph, a random Hermitian Gram matrix with the right zeros and row sums and
0 < p < 1/9, in general not positive. All equations must hold exactly, and so must the inequalities that only count events; the trace row of curvature.py
and the row Q <= 81/4 are compared with their definitions.   usage: formal.py MODEL equations SECONDS SEED [GRAPHFILE ...]   (then random graphs, graphtest.py)
        formal.py MODEL traces GRAPHFILE first last      MODEL: written by ../elem.py; needs DEGREE30 and H33_WORK"""
import sys,os,time; HERE=os.path.dirname(os.path.abspath(__file__)); ELEM=os.path.dirname(HERE); sys.path[:0]=[HERE,ELEM]; from red import *; import evalmodel as V; from collections import Counter,defaultdict
def read(path,k): return [tuple(int(x,16) for x in w.split(',')) for w in open(path).read().split('\n')[k].split()]
def adjacency(rows):
    a=np.zeros((30,30),bool)
    for i,r in enumerate(rows):
        for c in range(3):
            for y in range(10):
                if r[c]>>y&1: a[i,10*c+y]=True
    assert (a==a.T).all() and not np.diag(a).any(); assert not ((a@a.astype(int)>0)&a).any(); return a
CTX=[list(range(10*c,10*c+10)) for c in range(3)]
def formal(a,rng,spread=.02):
    p=np.concatenate([(lambda x:x/x.sum())(1+spread*rng.normal(size=10)) for _ in range(3)]); F=np.diag(p).astype(complex)
    for A in range(3):
        for B in range(A):
            I,J=np.nonzero(a[np.ix_(CTX[A],CTX[B])]); n=len(I); M=np.zeros((20,n)); M[I,range(n)]=1; M[10+J,range(n)]=1; b=np.concatenate([p[CTX[A]],p[CTX[B]]]); x=.03*(1+rng.normal(size=n))+.03j*rng.normal(size=n)
            x=x+np.linalg.lstsq(M,b-M@x,rcond=None)[0]; assert abs(M@x-b).max()<1e-12
            for i,j,v in zip(I,J,x): F[10*A+i,10*B+j]=v; F[10*B+j,10*A+i]=np.conj(v)
    return F
def rows(m):
    """rows whose condition is used by the exact checker"""
    f=lambda x:x.split(':')[0].replace('.py','') not in ALWAYS and x.replace('.py:apply','').replace('.py','') not in ALWAYS and x.replace('.py','') not in ALWAYS
    return [np.array([f(x) for x in m.tags[k]]) for k in ('eq','pos','blk')]
def types(a):
    d={}; L=[c for c in CTX]
    for i in range(30):
        for j in range(30):
            if i==j: continue
            A,B=i//10,j//10
            for o in ([(A,x,3-A-x) for x in range(3) if x!=A] if A==B else [(A,B,3-A-B)]):
                q=[]
                for c in o:
                    x=a[i,10*c:10*c+10].copy(); y=a[j,10*c:10*c+10].copy()
                    if j//10==c: x[j%10]=False
                    if i//10==c: y[i%10]=False
                    q.append((int((x&~y).sum()),int((y&~x).sum()),int((x&y).sum())))
                d[((0,0) if A==B else (0,1),((0,1),) if a[i,j] else (),tuple(q))]=1
    return d
def connected(a):
    for A in range(3):
        for B in range(A):
            I=CTX[A]+CTX[B]; s={I[0]}; w=[I[0]]
            while w:
                v=w.pop()
                for y in I:
                    if a[v,y] and y not in s: s.add(y); w.append(y)
            if len(s)<20: return False
    return True
def load_model(name):
    m=load(name); V.setup(m.ids); return m,{q[0] for q in m.ids if isinstance(q,tuple) and q and isinstance(q[0],tuple)}
def equations(name,T,seed,files):
    m,reps=load_model(name); src=open(ELEM+'/graphtest.py').read(); g=dict(__name__='graphtest',__file__=ELEM+'/graphtest.py'); keep=sys.argv; sys.argv=['graphtest.py',LIST,'1',seed]; exec(src[:src.index("t=time.time(); n=ok=0")],g); sys.argv=keep; graph=g['graph']; allowed=set(int(x) for x in open(os.environ.get('H33_WORK','.')+'/'+LIST).read().split())
    t=time.time(); seen=set(); n=tested=0; bad=Counter(); rng=np.random.default_rng(int(seed)); pool=[read(f,k) for f in files for k in range(len(open(f).read().split('\n'))-1)]; big=0
    while time.time()-t<T:
        if pool: a=adjacency(pool.pop())
        else:
            N=graph(); a=np.array([[bool(N[i]>>j&1) for j in range(30)] for i in range(30)])
        n+=1
        if not connected(a): continue
        k=types(a)
        if any(q not in m.pairs for q in k): continue
        new={m.pairs[q][0] for q in k}-seen
        if len(new)<3: continue
        F=formal(a,rng); vals,freq,miss=V.evaluate(V.Config(CTX,a,F),{q:i for q,i in m.ids.items() if q[0:1]!=('moment',)} if tested%10 else m.ids,reps); x=np.zeros(m.n); x[list(vals)]=list(vals.values()); x[0]=1; full=tested%10==0; tested+=1; seen|=new
        e=m.E@x; s=abs(m.E)@abs(x); b=np.flatnonzero(abs(e)>1e-8*np.maximum(1,s)); big=max(big,abs(e[[not m.tags['eq'][i].startswith('model.py') for i in range(len(e))]]).max()) if tested==1 else big
        for i in b:
            g=m.tags['eq'][i]
            if full or not g.startswith('model.py'): bad[g]+=1
        if miss: bad['no variable']+=1
        if tested%25==0: print(tested,'graphs of',n,'allowed pair types covered',len(seen&allowed),'of',len(allowed),'violations',dict(bad),'%.0fs'%(time.time()-t),flush=True)
    print('END',tested,'graphs of',n,'allowed pair types covered',len(seen&allowed),'of',len(allowed),'violations',dict(bad),'%.0fs'%(time.time()-t))
def traces(name,src,a0,b0):
    m,reps=load_model(name); tag=np.array(m.tags['pos']); W=defaultdict(lambda:[0,0,1.,0])
    for k in range(a0,b0):
        a=adjacency(read(src,k)); rng=np.random.default_rng(k); F=formal(a,rng); p=np.real(np.diag(F)); assert 0<p.min() and p.max()<1/9
        vals,freq,miss=V.evaluate(V.Config(CTX,a,F),m.ids,reps); x=np.zeros(m.n); x[list(vals)]=list(vals.values()); x[0]=1; e=m.P@x; s=abs(m.P)@abs(x)
        G=F/np.sqrt(np.outer(p,p)); u=np.sqrt(p); tr=lambda M:np.real(np.trace(M)); I=np.eye(30); E=G-1.5*I            # F on the span of the events has the spectrum of G, F psi = 3 psi
        N=16*(tr(G@E@E@E@E)-3*1.5**4); four=4*G@G@G-12*G@G+9*G-9*np.outer(u,u)                                          # <g_i| 4E^2 (off the state) |g_j> for E = F-3/2
        Y=sum(np.real((four[np.ix_(c,c)]*four[np.ix_(c,c)].T).sum()) for c in CTX)*100/30
        i=int(np.flatnonzero(tag=='curvature.py:apply:71')[0]); q=int(np.flatnonzero(tag=='coupled.py:Q:159')[0]); print(k,'10N-3Y: row %.10f direct %.10f'%(e[i],10*N-3*Y),' 81-4Q: row %.10f direct %.10f'%(e[q],81-4*(tr(G@G)-30)),'missing',len(miss),flush=True)
        sub=defaultdict(int)
        for j in np.flatnonzero(s>1e-9):
            t=tag[j]; key=t
            if t=='marginals.py:capacity:82': n=j-np.flatnonzero(tag==t)[0]; key=t+':row%d'%(n%4)
            w=W[key]; w[0]+=1; r=e[j]/s[j]; w[1]+=r<-1e-9; w[2]=min(w[2],r)
    print('lines that hold on all formal configurations:'); print('  ',' '.join('%s(%d)'%(t,w[0]) for t,w in sorted(W.items()) if not w[1])); print('others (need positivity or a degree cap):',' '.join('%s(%d/%d)'%(t,w[1],w[0]) for t,w in sorted(W.items()) if w[1]))
if __name__=='__main__':
    LIST=os.environ.get('H33_LIST','keep_two_mid_three.txt'); name,what,*r=sys.argv[1:]
    if what=='equations': equations(name,float(r[0]),r[1],r[2:])
    else: traces(name,r[0],int(r[1]),int(r[2]))
