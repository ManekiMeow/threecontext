"""Test bench for the review of the averaged (10,10,10) model.  Read-only use of the code under review; nothing here is part of the proof.

  from bench import *
  cfg=config(seed)            formal configuration: a genuine maximal triangle-free (10,10,10) graph and a random Hermitian matrix F of inner products <f_i|f_j> of the
                              thirty vectors f_i = P_i psi, with the right zeros and row sums (in every context the f_i sum to psi) and 0 < p_i < 1/9. F is NOT positive.
                              cfg.ctx (three lists of ten events), cfg.adj (30x30 bool), cfg.F, cfg.p, cfg.P (projections onto the contexts acting on coefficient
                              vectors), cfg.psi, cfg.I, cfg.ip(x,y)=<x|y>; see Config in evalmodel.py.  config(seed,leaf=True): with a leaf, leaf=False: without.
                              config(k,file='graphs.txt') uses the k-th stored graph (files graphs.txt with 434, graphs2.txt with 163 more regular graphs).
  M=Model()                   the complete model of the certificates (all degree classes, case leaf), stored line by line; loads in a second
  M.lines()                   dict {(kind,line): number of rows}; kind 'E' equation (= 0), 'I' inequality (>= 0), 'G' Gram block (positive semidefinite)
  M.rows(kind,'file.py:function:line')   list of Row(kind,index,line,form,loc); form is a dict {variable index: integer}, for 'G' a matrix of such dicts;
                              loc = small local variables of the code when the row was appended (degree classes, counts, ...; pair types as strings)
  x=M.x(cfg)                  values of all variables, computed from their definitions in evalmodel.py (moments=True: also the four-event moments, slower)
  M.value(row,x)              number, or numpy matrix for 'G';   M.names(form) the variables of a form by name with their coefficients
  M.scale(row,x)              sum of the absolute values of the terms, to judge rounding errors"""
import os,sys,random; from collections import Counter,namedtuple
SCR='/tmp/claude-0/s/787916103361/scratchpad'; ELEM='/home/user/threecontext/search/minimality_work/round10/elementary'; R10=os.path.dirname(ELEM)
os.environ['DEGREE30']=SCR+'/astra2/search/degree30'; os.environ['H33_WORK']=SCR+'/ctl'; sys.dont_write_bytecode=True; sys.path[:0]=[ELEM+'/control',ELEM]
import pickle,numpy as np, elem, evalmodel
ROWS=SCR+'/review/rows/'
Row=namedtuple('Row','kind index line form loc')
class Tag(tuple): pass
def small(v,depth=0):
    if isinstance(v,(int,str,bool,float,type(None))): return v
    if hasattr(v,'colours') and hasattr(v,'counts'): return 'pair colours=%s edges=%s counts=%s'%(v.colours,v.edges,v.counts)
    if isinstance(v,(tuple,list)) and depth<3 and len(v)<=12:
        w=[small(a,depth+1) for a in v]
        if all(a is not Ellipsis for a in w): return tuple(w)
    return Ellipsis
def where():
    f=sys._getframe(2); out=[]; loc=[]
    while f:
        n=os.path.basename(f.f_code.co_filename); out.append(f'{n}:{f.f_code.co_name}:{f.f_lineno}'); loc.append({k:w for k,w in ((k,small(v)) for k,v in list(f.f_locals.items())) if w is not Ellipsis and k!='self'})
        if len(out)>=(2 if out[0].split(':')[1]!='mass' else 3) or f.f_code.co_name=='problem': break
        f=f.f_back
    t=Tag(out); t.loc=loc; return t
elem.where=where
def _graphs():
    """the generator of graphtest.py (greedy maximal triangle-free graphs)"""
    src=open(ELEM+'/graphtest.py').read(); a=src.index('ctx=lambda'); b=src.index('def good'); g=dict(random=random,rnd=random.Random(0)); exec(src[a:b],g); return g
_G=_graphs()
def adjacency(seed,leaf=None,file=None,tries=20000):
    if file:
        r=[tuple(int(x,16) for x in w.split(',')) for w in open(R10+'/'+file).read().split('\n')[seed].split()]; a=np.zeros((30,30),bool)
        for i,m in enumerate(r):
            for c in range(3):
                for y in range(10):
                    if m[c]>>y&1: a[i,10*c+y]=True
        assert (a==a.T).all() and allowed(a); return a
    _G['rnd'].seed(seed)
    for _ in range(tries):
        N=_G['graph'](); a=np.array([[bool(N[i]>>j&1) for j in range(30)] for i in range(30)]); d=np.array([[a[i,10*c:10*c+10].sum() for c in range(3)] for i in range(30)]); o=[[d[i,c] for c in range(3) if c!=i//10] for i in range(30)]
        if min(map(min,o))<1 or leaf is not None and (min(map(min,o))==1)!=leaf or not allowed(a): continue
        return a
    raise ValueError('no graph found for this seed')
def types(a):
    d={}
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
def allowed(a):
    """only pair types that the model has (Elem.possible) and connected pair graphs"""
    for k in types(a):
        c,edge,n=k
        if not c[1] and any(z[0]==z[1]==0 for z in n[1:]): return False      # twins
        d,e=[tuple(z[i]+z[2]+int(bool(edge) and c[1-i]==t) for t,z in enumerate(n) if c[i]!=t) for i in (0,1)]
        if not elem.Elem.possible(None,c,edge,n,d,e) or max(sum(d),sum(e))>10 or max(d)<2 or max(e)<2: return False
    for A in range(3):
        for B in range(A):
            I=list(range(10*A,10*A+10))+list(range(10*B,10*B+10)); s={I[0]}; w=[I[0]]
            while w:
                v=w.pop()
                for y in I:
                    if a[v,y] and y not in s: s.add(y); w.append(y)
            if len(s)<20: return False
    return True
def gram(a,rng,spread=.02):
    C=[list(range(10*c,10*c+10)) for c in range(3)]
    while True:
        p=np.concatenate([(lambda x:x/x.sum())(1+spread*rng.normal(size=10)) for _ in range(3)])
        if p.max()<1/9 and p.min()>0: break
    F=np.diag(p).astype(complex)
    for A in range(3):
        for B in range(A):
            I,J=np.nonzero(a[np.ix_(C[A],C[B])]); n=len(I); M=np.zeros((20,n)); M[I,range(n)]=1; M[10+J,range(n)]=1; b=np.concatenate([p[C[A]],p[C[B]]]); x=.03*(1+rng.normal(size=n))+.03j*rng.normal(size=n); x=x+np.linalg.lstsq(M,b-M@x,rcond=None)[0]; assert abs(M@x-b).max()<1e-12
            for i,j,v in zip(I,J,x): F[10*A+i,10*B+j]=v; F[10*B+j,10*A+i]=np.conj(v)
    return C,F
def config(seed,leaf=None,file=None,a=None):
    a=adjacency(seed,leaf,file) if a is None else a; C,F=gram(a,np.random.default_rng(seed)); return evalmodel.Config(C,a,F)
def degree_classes(cfg):
    D=set()
    for i in range(30):
        A=i//10; d=tuple(int(cfg.adj[i,cfg.ctx[c]].sum()) for c in range(3) if c!=A); D|={d,d[::-1]}
    return D
class Model:
    def __init__(s): d=pickle.load(open(ROWS+'names.pkl','rb')); s.ids,s.reps,s.count=d['ids'],d['reps'],d['count']; s.inv={v:k for k,v in s.ids.items()}; evalmodel.WORDS.clear(); evalmodel.setup(s.ids)
    def lines(s): return dict(s.count)
    def rows(s,kind,line): return [Row(kind,i,line,f,l) for i,f,l in pickle.load(open(ROWS+kind+'_'+line.replace(':','_')+'.pkl','rb'))]
    def x(s,cfg,moments=False):
        ids=s.ids if moments else {q:i for q,i in s.ids.items() if q[0:1]!=('moment',)}; vals,freq,miss=evalmodel.evaluate(cfg,ids,s.reps); assert not miss,miss[:3]; x=np.zeros(max(s.ids.values())+1); x[list(vals)]=list(vals.values()); x[0]=1; return x
    def value(s,row,x):
        f=lambda r:float(sum(c*x[i] for i,c in r.items())); return np.array([[f(e) for e in r] for r in row.form]) if row.kind=='G' else f(row.form)
    def scale(s,row,x): return max(sum(abs(c*x[i]) for i,c in e.items()) for r in row.form for e in r) if row.kind=='G' else sum(abs(c*x[i]) for i,c in row.form.items())
    def names(s,form): return {s.inv.get(i,1 if i==0 else i):c for i,c in form.items() if c}
def write():
    """build the complete model once and store it by code line"""
    import time,checkE; t=time.time(); m=elem.problem(checkE.classes(),False,'leaf'); print('built %.0fs'%(time.time()-t),flush=True); os.makedirs(ROWS,exist_ok=True); groups={}
    for k,T in (('E',m.eq),('I',m.pos),('G',m.blocks)):
        for i,(f,g) in enumerate(zip(T,T.tags)):
            loc={}
            for l in (getattr(g,'loc',None) or [])[::-1]: loc.update(l)
            clean=lambda r:{a:int(c) for a,c in r.items() if c}
            groups.setdefault((k,elem.line(g)),[]).append((i,[[clean(e) for e in r] for r in f] if k=='G' else clean(f),loc))
    for (k,l),v in groups.items(): pickle.dump(v,open(ROWS+k+'_'+l.replace(':','_')+'.pkl','wb'),protocol=4)
    reps={q[0] for q in m.ids if isinstance(q,tuple) and q and isinstance(q[0],tuple)}; pickle.dump(dict(ids=dict(m.ids),reps=reps,count={k:len(v) for k,v in groups.items()}),open(ROWS+'names.pkl','wb'),protocol=4)
    import resource; print('stored',len(groups),'lines',{k:sum(len(v) for (a,l),v in groups.items() if a==k) for k in 'EIG'},'%.0fs'%(time.time()-t),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB')
if __name__=='__main__' and sys.argv[1:]==['write']: write()
