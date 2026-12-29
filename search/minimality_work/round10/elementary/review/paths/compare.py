"""Compare every stored row of this part with the witness of witness.py on formal configurations.
usage: compare.py SECONDS OUT.pkl spec [spec ...]     spec: random:SEED0  leaf:SEED0  noleaf:SEED0  stored:graphs.txt:K0  stored:graphs2.txt:K0  file:adjacencies.npy
  file: if there is a file adjacencies.txt with seeds next to it, they are used for the inner products: out/bench_leaf.npy with out/bench_leaf.txt gives config(seed,leaf=True)
  drop:adjacencies.npy (the graphs of the file, with overlap zero on a sixth of the edges: neighbours of the completed graph may be orthogonal)
The specs are used in turn. OUT.pkl: per line the set of rows met with a nonzero value, the largest relative deviation, the list of graphs."""
import time; T0=time.time()
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review/paths')
from bench import *; import witness; from witness import direct,capnum; from fractions import Fraction
MOD=('swapped.py','swapped_twice.py','pathcov.py','wedges.py')

def groups(M,form,x,which):
    """split the value of a form by which(name) -> index of the group"""
    v={}
    for i,c in form.items():
        k=which(M.inv.get(i,0) if i else 'one'); v[k]=v.get(k,0)+c*x[i]
    return v
def kind(name):
    if name=='one' or name[0]=='moment': return 'one'
    if isinstance(name[0],tuple): return 'pair%d'%name[0][0][1]
    return name[1] if name[0] in ('four','d19') else name[0]

def rowclass(M,r):
    """the class of a row, from the local variables of the code (names only) or from the variables of the form"""
    l,o=r.line,r.loc
    if l in ('swapped.py:apply:83','swapped.py:apply:77'): h,c,q=o['key']; return (o['dest'],h,c,q)
    if l in ('swapped.py:apply:90','swapped.py:apply:91'):
        s=set(); e=set()
        for i in r.form:
            n=M.inv[i]
            if n[0]=='four': s.add((n[2],n[3][0]))
            elif n[0]=='energy': q=n[1]; e.add((q[0][1]+q[0][2]+1,q[2][1]+q[2][2]))      # degrees of the second root of an edge: towards the first root, towards the third context
        assert len(s)<=1
        if len(e)>1: k=(1,(0,next(iter(e))[0])); assert len({a for a,_ in e})==1
        else:
            (h,)=e; k=(0,h)
            if (h[0]==9): # degree 9 towards the first root: only (9,1), the two cases differ by the order of the rows (all dest=0 rows and dest=1 rows alternate in creation)
                k=None
        if s: assert k is None or k==next(iter(s)); return next(iter(s))
        return k
    if l=='swapped_twice.py:apply:42': return o['d']
    if l in ('pathcov.py:apply:28','pathcov.py:apply:30'): d,q=o['d'],o['pair']; return (d,q[1] if q[0]==d else q[0])
    if l=='pathcov.py:apply:63': return o['key']
    if l=='pathcov.py:apply:35': return (o['d'],int(any(M.inv[i][0]=='energy' for i in r.form)))
    if l=='wedges.py:apply:70': return o['d']
    if l=='wedges.py:apply:82': return (o['d'],o['cross'])
    if l=='wedges.py:apply:80': return (o['d'],o['a'],o['b'],o['cross'])
    if l in ('wedges.py:apply:85','wedges.py:apply:90'): return (o['d'],o['a'])
    if l in ('wedges.py:apply:130','wedges.py:apply:132'): return (o['dest'],o['a'],o['b'])
    if l in ('wedges.py:apply:57','wedges.py:apply:63'): return (o['d'],o['e'])
    if l=='wedges.py:apply:60':
        n=[M.inv[i] for i in r.form if M.inv[i][:2]==('four','edge2')]; (n,)=n; return (o['d'],o['e'],None)
    if l=='wedges.py:apply:101': return o['d']
    return 0

def blockclasses(M,r):
    """columns of swapped_twice 42: class (number of common neighbours, pooled degree of the partner towards the middle context) read off the diagonal entry"""
    out=[]
    for a in range(2,len(r.form)):
        s=set()
        for i,c in r.form[a][a].items():
            (col,ed,cnt),idx=M.inv[i]; assert col==(0,1) and not ed and idx in (0,1); s.add((cnt[2][2],min(4,cnt[2][idx]+cnt[2][2])))
        assert len(s)==1; out.append(next(iter(s)))
    assert len(set(out))==len(out); return out

class Rows:
    def __init__(s,M):
        s.M=M; s.R=[(k,l,M.rows(k,l)) for k,l in sorted(M.lines()) if l.split(':')[0] in MOD]; s.cls={}
        for k,l,R in s.R:
            last=None
            for q,r in enumerate(R):
                c=rowclass(M,r)
                if l=='wedges.py:apply:60': c=(c[0],c[1],q%2)          # the two rows of a pair are appended together
                s.cls[r.kind,r.index]=c
        s.cols={r.index:blockclasses(M,r) for k,l,R in s.R if l=='swapped_twice.py:apply:42' for r in R}

def compare(S,x,W,stat,tag):
    M=S.M
    for k,l,R in S.R:
        D=W.get(k+' '+l,{}); st=stat.setdefault((k,l),dict(rows=len(R),met=set(),dev=0.,abs=0.,low=0.,bad=[]))
        for r in R:
            c=S.cls[r.kind,r.index]; sc=M.scale(r,x)
            if k=='E':
                g=groups(M,r.form,x,kind); f=lambda *n:sum(g.get(a,0) for a in n)
                if l=='swapped.py:apply:83': have=[f('swap'),f('pair0','pair1')]; want=D.get(c,(0,0))
                elif l=='swapped.py:apply:89': j=r.index-R[0].index; have=[f('one'),f('energy'),f('pair0','pair1'),f('swap')]; want=D['ABC'[j]]
                elif l=='swapped_twice.py:apply:43': have=[f('pair0'),f('energy'),f('pair1')]; want=D[0]
                elif l=='wedges.py:apply:70': have=[f('edge2'),f('half_second')]; want=D.get(c,(0,0))
                elif l=='wedges.py:apply:82': have=[f('diag','diag_mix'),f('intra','inter')]; want=D.get(c,(0,0))
                elif l=='wedges.py:apply:130': have=[f('intra','inter','edge4'),f('norm')]; want=D.get(c,(0,0))
                assert abs(sum(g.values())-M.value(r,x))<1e-9*(1+sc); have=np.array(have+[sum(g.values())]); want=np.append(want,0.)
            elif k=='G':
                have=M.value(r,x); n=len(have)
                if l=='swapped.py:apply:77': q=D.get(c); ids=[0]+[a+1 for a,m in enumerate(c[2]) if m]; want=np.zeros((n,n)) if q is None else q[np.ix_(ids,ids)]
                elif l=='swapped_twice.py:apply:42':
                    want=np.zeros((n,n))
                    for w,v0,cl in D.get(c,[]):
                        V=np.array(v0+[cl.get(a,np.zeros(30,complex)) for a in S.cols[r.index]]); assert set(cl)<=set(S.cols[r.index]); want+=w*10*np.real(V.conj()@S.F@V.T)
                elif l=='pathcov.py:apply:71': want=D['centre']-D['paths']; have=np.concatenate([have,[[sum(-c0*x[i] for i,c0 in r.form[a][b].items() if M.inv[i][1]=='pathcov') for b in (0,1)] for a in (0,1)]]); want=np.concatenate([want,D['paths']])
                elif l=='wedges.py:apply:101':
                    q=D.get(c); ids=[0,1]+[2+a+5*i for u,a,i in r.loc['L_']]; want=np.zeros((n,n)) if q is None else q[np.ix_(ids,ids)]
                    if q is not None: rest=[a for a in range(12) if a not in ids]; assert abs(q[rest]).max(initial=0)<1e-12
                else: want=D.get(c,np.zeros((n,n)))
            else:
                have=M.value(r,x)
                if l=='pathcov.py:apply:28':
                    a,b=elem.cap(c[0]); q=D.get(c,np.zeros(2)); want=a*q[0]-b*q[1]; assert Fraction(a,b)==capnum(c[0]),(c,a,b,capnum(c[0]))
                elif l=='pathcov.py:apply:35':
                    q=D.get(c,0.)
                    if c[1]: a,b=elem.cap(c[0]); q=np.zeros(2) if np.isscalar(q) else q; want=a*q[0]-b*q[1]
                    else: want=q
                elif l in ('swapped.py:apply:90','swapped.py:apply:91'): want=2520*D.get(c,0.)
                elif l=='wedges.py:apply:132': want=r.loc['den']*D.get(c,0.)
                else: want=D.get(c,0.)
            dev=float(np.max(abs(np.asarray(have)-np.asarray(want)))); size=max(sc,float(np.max(abs(np.asarray(want)))))
            if size>1e-9: st['met'].add(r.index); st['dev']=max(st['dev'],dev/size)
            elif dev>1e-9: size=1e-9
            if dev>1e-7*(size+1e-3): st['bad'].append((tag,r.index,c,np.asarray(have).tolist(),np.asarray(want).tolist())); st['abs']=max(st['abs'],dev)
            if k=='I': st['low']=min(st['low'],have/max(size,1e-30) if size>1e-9 else 0)
            if k=='G' and l!='pathcov.py:apply:71': st['low']=min(st['low'],float(np.linalg.eigvalsh(have)[0])/size if size>1e-9 else 0)

def thin(b,seed):
    """formal configuration on the graph b whose Gram matrix lives on a subgraph (all three pair graphs still connected, so that the row sums can be solved)"""
    rng=np.random.default_rng(seed); c=b.copy(); E=[(i,j) for i in range(30) for j in range(i) if b[i,j]]; rng.shuffle(E); left=len(E)//6
    def connected(c):
        for A in range(3):
            for B in range(A):
                I=np.r_[10*A:10*A+10,10*B:10*B+10]; m=c[np.ix_(I,I)]; v=np.zeros(20,bool); v[0]=True
                for _ in range(20): v=v|(m@v)
                if not v.all(): return False
        return True
    for i,j in E:
        if not left: break
        c[i,j]=c[j,i]=False
        if connected(c): left-=1
        else: c[i,j]=c[j,i]=True
    C,F=gram(c,rng); return evalmodel.Config(C,b,F)
def graphs(specs):
    k=0; dead=set()
    pos=[int(s.split(':')[-1]) if s.split(':')[0] not in ('file','drop') else 0 for s in specs]; arr=[np.load(s[5:]) if s[:5] in ('file:','drop:') else None for s in specs]
    while len(dead)<len(specs):
        for a,s in enumerate(specs):
            if a in dead: continue
            t=s.split(':'); n=pos[a]; pos[a]+=1
            try:
                if t[0]=='stored': yield 'stored %s %d'%(t[1],n),config(n,file=t[1])
                elif t[0]=='drop':          # neighbours of the completed graph that are orthogonal: overlaps are zero on about a sixth of the edges
                    if n>=len(arr[a]): dead.add(a); continue
                    b=arr[a][n]; yield 'drop %s %d'%(t[1].split('/')[-1],n),thin(b,n)
                elif t[0]=='file':
                    if n>=len(arr[a]): dead.add(a); continue
                    sd=t[1].replace('.npy','.txt'); sd=int(open(sd).read().split()[n]) if os.path.exists(sd) else n          # with the seeds of the bench this is config(seed,leaf=True)
                    yield '%s %d'%(t[1].split('/')[-1],sd),config(sd,a=arr[a][n])
                else: yield '%s %d'%(t[0],n),config(n,leaf={'random':None,'leaf':True,'noleaf':False}[t[0]])
            except IndexError: dead.add(a)
            except (ValueError,AssertionError) as e: pass
def prepare101(S):
    """columns of the blocks of wedges.py:101 as (degree pair, class, side), read off the diagonal entries of the row"""
    M=S.M
    for k,l,R in S.R:
        if l=='wedges.py:apply:101':
            # the list L of the code belongs to the previous class when the row is appended after it is rebuilt: take it from the row itself
            for r in R:
                L=[]
                for a in range(2,len(r.form)):
                    n=[M.inv[i] for i in r.form[a][a]]; assert len(n)==1 and n[0][:2]==('four','intra') and n[0][3]==n[0][4]; L.append((n[0][2],n[0][3]))
                d=r.loc['d']; half=len([1 for u,a in L if u==d]);
                if d==d[::-1]: assert L[:len(L)//2]==L[len(L)//2:]; r.loc['L_']=[(u,a,int(q>=len(L)//2)) for q,(u,a) in enumerate(L)]
                else: r.loc['L_']=[(u,a,int(u!=d)) for u,a in L]; assert all(u in (d,d[::-1]) for u,a in L)
if __name__=='__main__':
    T=float(sys.argv[1]); out=sys.argv[2]; M=Model(); S=Rows(M); prepare101(S)
    stat={}; used=[]; kinds=Counter()
    for tag,cfg in graphs(sys.argv[3:]):
        x=M.x(cfg); S.F=cfg.F; W=direct(cfg); compare(S,x,W,stat,tag); used.append(tag); kinds[tag.split()[0]+(' leaf' if min(min(v) for v in ([int(cfg.adj[i,cfg.ctx[c]].sum()) for c in range(3) if c!=i//10] for i in range(30)))==1 else ' no leaf')]+=1
        if time.time()-T0>T: break
    print('graphs',len(used),dict(kinds),'%.0fs'%(time.time()-T0))
    for (k,l),s in sorted(stat.items()): print('%s %-26s rows %5d  met with nonzero value %5d  largest relative deviation %.1e  lowest relative value/eigenvalue %.1e  deviating %d'%(k,l,s['rows'],len(s['met']),s['dev'],s['low'],len(s['bad'])))
    for (k,l),s in sorted(stat.items()):
        for b in s['bad'][:2]: print('  BAD',k,l,str(b)[:600])
    pickle.dump(dict(stat={k:dict(rows=s['rows'],met=s['met'],dev=s['dev'],low=s['low'],bad=len(s['bad'])) for k,s in stat.items()},graphs=used,kinds=kinds),open(out,'wb'))
    import resource; print(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB')
