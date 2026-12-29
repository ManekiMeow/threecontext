"""Control of the controls: the four modules are run again from their source, once unchanged and once with a deliberate error, on a small model (few degree classes), and the numerical
comparison and the symbolic comparison must notice every error that changes a row.  Mutations: a string in a copy of the source of one module (in memory only, nothing is written).
usage: mutate.py            (about a minute)"""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review/paths')
import inspect,types as ty,time
from bench import *; import symbolic as sy; from compare import Rows,rowclass
from model import Form
SRC={n:inspect.getsource(sys.modules[n]) for n in ('swapped','swapped_twice','pathcov','wedges')}
SRC['swapped']=SRC['swapped'].replace('range(1, 8)','range(1, 11)')
MUT=[('swapped','10 * d[0])','9 * d[0])',1),('swapped','10 * d[1])','10 * d[0])',1),('swapped','d[dest] - int(not dest)','d[dest]',1),('swapped','10 * (10 - d[dest])','10 * (9 - d[dest])',1),('swapped','freq = 9 + dest','freq = 10',1),
     ('swapped','for dest, k in enumerate([h, (0, h[0])])','for dest, k in enumerate([h, (0, h[1])])',1),('swapped','10 * p.counts[2][2])','9 * p.counts[2][2])',1),('swapped','p.proj(0, 1)), 9 * m)','p.proj(0, 2)), 9 * m)',1),
     ('swapped','t - 2 * x + a','t - x + a',1),('swapped','den // (k - m)','den // k',1),('swapped','den // m)','den)',1),('swapped','A, B, C = -1 * s.one, -1 * s.one, Form()','A, B, C = -1 * s.one, Form(), Form()',1),
     ('swapped_twice','10 * p.degree()[1]','10 * p.degree()[0]',1),('swapped_twice','9 * m)','10 * m)',1),('swapped_twice','s.rows(1, d[::-1])','s.rows(1, d)',1),('swapped_twice','k = 1 if d <= d[::-1] else 2','k = 1',1),('swapped_twice','min(4, e[1])','min(4, e[0])',1),
     ('pathcov','d[0] * B[d] - H[d], a','d[1] * B[d] - H[d], a',1),('pathcov','a * (d[0] * z[d] - t[d])','a * (d[0] * z[d] - 2 * t[d])',1),('pathcov','m * p.r, p.g[j][j]','p.r, p.g[j][j]',1),('pathcov','2 * total(d[dest] * H[d] for d in t)','total(d[dest] * H[d] for d in t)',1),
     ('pathcov','+ 2 * total(H.values())','+ total(H.values())',1),('pathcov','a * s.energy[p.renamed(True, False).counts] - b * u','a * s.energy[p.counts] - b * u',1),
     ('wedges','10 * a - 9 * u, 10 * b - 9 * v','10 * a - 9 * v, 10 * b - 9 * u',1),('wedges','h[d] - d[0] * H','h[d] - d[1] * H',1),('wedges','p.degree(i)[::-1] if dest else p.degree(i)','p.degree(i)',1),('wedges','(9 + dest) * total','9 * total',1),
     ('wedges','sums.add(f[d, a], -1)','sums.add(f[d, a], -2)',1),('wedges','if not dest and a == b:','if a == b:',1),('wedges','(den // m) * x','x',1),('wedges','int(flip)','int(not flip)',1),('wedges','for b in A[e])\n            )','for b in A[d])\n            )',1),
     ('wedges','if d[1] <= 2:','if d[1] <= 3:',1)]
def apply(M,name,src):
    """rows appended by one module when it is run on the stored model (pairs, energies and names from the stored variables)"""
    s=Small(M); m=ty.ModuleType(name); m.__dict__['__name__']=name; exec(compile(src,name+'.py','exec'),m.__dict__)
    if name=='swapped': m.apply(s,mode='medium')
    elif name=='pathcov': m.apply(s,same=False)
    else: m.apply(s)
    return s
class Small:
    """the parts of the model that the four modules use, rebuilt from the names of the stored variables"""
    def __init__(s,M):
        from projections import Pair
        s.M=M; s.eq,s.pos,s.blocks=elem.T(),elem.T(),elem.T(); s.one=Form({0:1}); s.pairs={}; s.energy={}; s.extra={}
        var=lambda name: Form() if name is None else Form({M.ids[name]:1})
        for q in sorted(M.reps):
            T=(q[0][1],int(bool(q[1])),q[2]); lab=[(a,t) for a in range(3) for t in (1,2,3) if q[2][a][t-1]]; pr=[(r,a,t) for a,t in lab if a not in q[0] for r in (0,1) if t>>r&1]
            V=['i','j']+[('S',)+c for c in lab]+[('P','ij'[r],a,t) for r,a,t in pr]; n=len(V)+1; g=[[Form() for _ in range(n)] for _ in range(n)]
            for a in range(1,n):
                for b in range(1,a+1): g[a][b]=g[b][a]=var(sy.name0(T,V[a-1],V[b-1]))
            for a in range(1,3+len(lab)): g[0][a]=g[a][0]=g[a][a]
            r=Form({M.ids[q,'r']:1}); g[0][0]=10*r
            for a,(rr,c,t) in enumerate(pr,3+len(lab)): g[0][a]=g[a][0]=g[rr+1][3+lab.index((c,t))]
            p=Pair(q[2],q[0],q[1],r,g,lab,{c:3+len(lab)+a for a,c in enumerate(pr)})
            for flip in (0,1):
                for ex in ((0,1) if not q[0][1] else (0,)):
                    v=p.renamed(flip,ex); s.pairs.setdefault((q[0],q[1],v.counts),v)
        for p in s.pairs.values():
            if p.edges: s.energy[p.counts]=Form({M.ids['energy',p.counts]:1})
    def rows(s,dest,degree=None):
        for p in s.pairs.values():
            if p.colours[1]==dest and (degree is None or p.degree()==degree): yield p
    def var(s,*name):
        if name not in s.M.ids: s.extra[name]=len(s.M.ids)+len(s.extra)+1000; s.M.ids[name]=s.extra[name]; s.M.inv[s.extra[name]]=name
        return Form({s.M.ids[name]:1})
CACHE={}
def normal(M,r):
    """a row in canonical names, the columns of swapped_twice 42 in a fixed order"""
    if r.kind!='G': return repr(sorted(sy.canon(r.form).items(),key=repr))
    n=len(r.form); o=list(range(n))
    if r.line=='swapped_twice.py:apply:42': b=sy.blockclasses(M,r); o=[0,1]+[2+b.index(a) for a in sorted(b)]
    return repr([[sorted(sy.canon(r.form[a][b]).items(),key=repr) for b in o] for a in o])
def verdict(M,s,name):
    """symbolic comparison of all rows of a run"""
    clean=lambda r:{a:int(c) for a,c in r.items() if c}; bad=Counter(); n=0; groups={}
    for k,T in (('E',s.eq),('I',s.pos),('G',s.blocks)):
        for i,(f,g) in enumerate(zip(T,T.tags)):
            loc={}
            for l in g.loc[::-1]: loc.update(l)
            groups.setdefault((k,elem.line(g)),[]).append(Row(k,i,elem.line(g),[[clean(e) for e in r] for r in f] if k=='G' else clean(f),loc))
    for (k,l),R in groups.items():
        sy.FIRST[k,l]=R[0].index
        for q,r in enumerate(R):
            n+=1
            try:
                c=rowclass(M,r)
                if l=='wedges.py:apply:60': c=(c[0],c[1],q%2)
                key=(k,l,repr(c),q if l.endswith('py:apply:89') else 0,repr(sy.blockclasses(M,r)) if l=='swapped_twice.py:apply:42' else r.loc.get('den') if l.startswith('wedges') else 0)
                if key not in CACHE: CACHE[key]=sy.expected(k,l,c,r)
                want=CACHE[key]; have=[[sy.canon(e) for e in x] for x in r.form] if k=='G' else sy.canon(r.form)
                if have!=want: bad[k+' '+l.split(':')[-1]]+=1
            except (AssertionError,KeyError,ValueError,ZeroDivisionError,StopIteration) as e: bad[k+' '+l.split(':')[-1]+' '+type(e).__name__]+=1
    return n,bad,groups
if __name__=='__main__':
    t=time.time(); M=sy.M; sy.FIRST={}; base={}
    for name in SRC:
        s=apply(M,name,SRC[name]); n,bad,G=verdict(M,s,name); base[name]=G
        same=all(Counter(normal(M,a) for a in G[k])==Counter(normal(M,b) for b in M.rows(*k)) for k in G) and {k for k in M.lines() if k[1].startswith(name+'.py')}==set(G)
        print('%-14s unchanged source: rows %5d  differing from the statement %d  the same set of rows as the stored ones: %s'%(name,n,sum(bad.values()),same),flush=True)
    lines=0
    for name,a,b,c in MUT:
        if time.time()-t>float(sys.argv[2] if len(sys.argv)>2 else 95): print('time'); break
        if len(sys.argv)>1 and MUT.index((name,a,b,c))<int(sys.argv[1]): continue
        assert SRC[name].count(a)>=c,(name,a); s=apply(M,name,SRC[name].replace(a,b)); n,bad,G=verdict(M,s,name); print(MUT.index((name,a,b,c)),'%-14s'%name,repr(a),'->',repr(b),': noticed in',sum(bad.values()),'rows',dict(bad) if bad else 'NOT NOTICED',flush=True)
