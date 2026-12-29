"""Own helper of the second referee: graphs, local vectors, direct averages. Only the raw data (contexts, adjacency, inner products F of the thirty f_i) are taken from the bench."""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); from bench import *
from itertools import permutations; from collections import defaultdict
COV=np.load('/tmp/claude-0/s/787916103361/scratchpad/review/energies/cov.npz')['a']
def deg(a,i,c): return int(a[i,10*c:10*c+10].sum())
def classes_of(a): return Counter((deg(a,i,Y),deg(a,i,Z)) for X,Y,Z in permutations(range(3)) for i in range(10*X,10*X+10))
class O:
    """coefficient vectors over f_1..f_30, inner product <x|y> = x* F y"""
    def __init__(s,cfg):
        s.F=np.array(cfg.F); s.p=np.real(np.diag(s.F)); s.a=np.array(cfg.adj,bool); s.n=30; s.t=10*s.p; I=np.eye(30,dtype=complex); s.f=I; s.g=[I[i]/np.sqrt(s.p[i]) for i in range(30)]
        s.psi=I[:10].sum(0); s.P=[]
        for c in range(3):                          # projection onto a context: sum of |g_i><g_i|
            M=np.zeros((30,30),complex)
            for i in range(10*c,10*c+10): M+=np.outer(s.g[i],s.g[i].conj()@s.F)
            s.P.append(M)
        s.J=np.outer(s.psi,s.psi.conj()@s.F); s.Fop=s.P[0]+s.P[1]+s.P[2]; s.S=2*s.Fop-3*np.eye(30)-3*s.J; s.G=np.array([[s.ip(x,y) for y in s.g] for x in s.g])
    def ip(s,x,y): return x.conj()@s.F@y
    def N(s,i,c): return [y for y in range(10*c,10*c+10) if s.a[i,y]]
    def d(s,i,Y,Z): return (len(s.N(i,Y)),len(s.N(i,Z)))
    def roots(s):
        """six orders (X,Y,Z), i in X: everything that belongs to i"""
        for X,Y,Z in permutations(range(3)):
            for i in range(10*X,10*X+10):
                r=type('R',(),{})(); r.X,r.Y,r.Z,r.i=X,Y,Z,i; r.NY,r.NZ=s.N(i,Y),s.N(i,Z); r.d=(len(r.NY),len(r.NZ)); g=r.g=s.g[i]; PX,PY,PZ=s.P[X],s.P[Y],s.P[Z]; r.u,r.v=PY@g,PZ@g; r.z,r.w=PZ@r.u,PY@r.v; r.U,r.V=r.u-PX@r.u,r.v-PX@r.v; r.rho=g-r.u-r.v; r.m,r.mm=sum(s.t[y] for y in r.NY),sum(s.t[y] for y in r.NZ); r.q,r.qq=np.real(s.ip(r.u,r.u)),np.real(s.ip(r.v,r.v)); r.t=s.t[i]; yield r
def cfg_of(a,seed=0,spread=.02): 
    C,F=gram(a,np.random.default_rng(seed),spread); return evalmodel.Config(C,a,F)
def pick(want,k=1):
    """stored graphs that contain the wanted classes"""
    out=[]
    for n,a in enumerate(COV):
        c=classes_of(a)
        if all(w in c for w in want): out.append(n)
        if len(out)==k: break
    return out
def xvals(M,cfg,moments=False): return M.x(cfg,moments)
class Report:
    def __init__(s): s.r=defaultdict(lambda:[0,0,0.0,0]); s.bad=[]
    def add(s,line,want,got,scale=1.0,tag=None):
        e=np.abs(np.asarray(want)-np.asarray(got)).max()/max(scale,1e-12); r=s.r[line]; r[0]+=1; r[1]+=bool(np.abs(np.asarray(want)).max()>1e-9); r[2]=max(r[2],e)
        if e>1e-9: r[3]+=1; s.bad.append((line,tag,e))
    def show(s):
        for k,v in s.r.items(): print('%-34s comparisons %6d nonzero %6d largest relative deviation %.1e deviating %d'%(k,*v))
        if s.bad: print('BAD',s.bad[:6])
