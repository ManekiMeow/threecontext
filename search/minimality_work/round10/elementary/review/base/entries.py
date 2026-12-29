"""Inner products of the vectors attached to an ordered pair of events, as linear forms in the variables of the model (own derivation).

For a pair type t = (c,e,n) (types_own.py) the vectors are   psi;  ('f',s) = f_i, f_j for s = 0,1;  ('S',a,m) = sum of f_y over the cell (a,m), m = 1: adjacent to i only,
2: to j only, 3: to both;  ('P',s,a,m) = P_T f_i or P_T f_j, T the cell (a,m) with bit s in m and a the context of neither root (P_T: projection onto the span of T).
E.ip(t,u,v) = 10 * average over all (order of the contexts, i, j) of type t of Re<u|v>, as a form {variable: integer}, by the rules
  psi.f = f.f;  psi.S_T = S_T.S_T;  psi.P_T f = S_T.f;   f_i.f_j = 0 unless i ~ j;   f_s.S_T = 0 unless T consists of neighbours of s;
  S_T.S_U = 0 if T, U are cells of one context or of neighbours of a common root;   f_s.P_T f_s = |P_T f_s|^2;  f_s'.P_T f_s = P_T f_s'.P_T f_s (0 if s' is not adjacent to T)
  S_T.P_T f = S_T.f;   P_T f.S_U = P_T f.P_U f' = 0 if T, U are different cells of one context or have a common root;
and otherwise the entry is the variable that evalmodel.py defines for the pair in the orientation that has a name in the model.
Variables that a symmetry of the pair type exchanges have the same average; canon maps each variable to the smallest one of its class."""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review/base')
from types_own import enumerate_types,rename,symmetries,classes
PSI=('psi',); F0=('f',0); F1=('f',1)
def cells(t): return [(a,m) for a in range(3) for m in (1,2,3) if t[2][a][m-1]]
def projections(t): return [(s,a,m) for a,m in cells(t) if a not in t[0] for s in (0,1) if m>>s&1]
def vectors(t): return [PSI,F0,F1]+[('S',a,m) for a,m in cells(t)]+[('P',)+q for q in projections(t)]
def degree(t,s):
    """degrees of root s in the two other contexts, in the order of the names"""
    c,e,n=t; return tuple(n[a][s]+n[a][2]+(1 if e and c[1-s]==a else 0) for a in range(3) if a!=c[s])
def common(t): return tuple(x[2] for x in t[2])
def move(v,f,pi):
    m=lambda x:(0,2,1,3)[x] if f else x
    if v[0]=='psi': return v
    if v[0]=='f': return ('f',v[1]^f)
    if v[0]=='S': return ('S',pi[v[1]],m(v[2]))
    return ('P',v[1]^f,pi[v[2]],m(v[3]))
class Entries:
    def __init__(s,M):
        s.ids=M.ids; s.reps=M.reps; s.rep={}; s.types=enumerate_types()
        for t in s.types:
            for f,e in symmetries(t):
                r,pi=rename(t,f,e)
                if r in s.reps: s.rep[t]=(r,f,pi); break
        s.pos={}; s.canon={}
        for r in s.reps:
            L=vectors(r); s.pos[r]={v:k for k,v in enumerate(L)}
            auto=[(f,rename(r,f,e)[1]) for f,e in symmetries(r) if (f,e)!=(0,0) and rename(r,f,e)[0]==r]
            if auto:
                for x in range(len(L)):
                    for y in range(x+1):
                        q=s.raw(r,L[x],L[y])
                        if q is None: continue
                        o={q}|{s.raw(r,move(L[x],f,pi),move(L[y],f,pi)) for f,pi in auto}; assert None not in o; k=min(s.canon.get(z,z) for z in o)
                        for z in o: s.canon[z]=k
        assert all(s.canon[s.canon[z]]==s.canon[z] for z in s.canon)          # orbits of a group: the smallest element is well defined
    def raw(s,r,u,v):
        """variable of Re<u|v> for the type r, in the orientation named in the model; None: identically zero"""
        ids=s.ids; pos=s.pos[r]; k=lambda *z:ids[(r,)+z]
        if pos[u]<pos[v]: u,v=v,u                                       # u is the later vector
        if u==PSI: return k('r')
        if v==PSI:
            if u[0]=='f': return k(u[1])
            if u[0]=='S': return k(pos[u],pos[u])
            return s.raw(r,('S',u[2],u[3]),('f',u[1]))
        if u[0]=='f':
            if u==v: return k(u[1])
            return k('x') if r[1] else None
        if u[0]=='S':
            if v[0]=='f': return k(pos[u],v[1]+1) if u[2]>>v[1]&1 else None
            if u==v: return k(pos[u],pos[u])
            return None if u[1]==v[1] or u[2]&v[2] else k(pos[u],pos[v])
        _,q,a,m=u; h=pos['S',a,m]
        if v[0]=='f':
            if v[1]==q: return k('norm',q,h)
            return k('cross',a) if m==3 else None
        if v[0]=='S':
            if v==('S',a,m): return k(h,q+1)
            return None if v[1]==a or v[2]&m else k('entry',pos[u],pos[v])
        _,q2,a2,m2=v
        if (a2,m2)==(a,m): return k('norm',q,h) if q==q2 else k('cross',a)
        return None if a==a2 or m&m2 else k('entry',pos[u],pos[v])
    def ip(s,t,u,v):
        r,f,pi=s.rep[t]; q=s.raw(r,move(u,f,pi),move(v,f,pi))
        if q is None: return {}
        return {s.canon.get(q,q):10 if u==v==PSI else 1}
    def freq(s,t): return {s.ids[s.rep[t][0],'r']:1}
    def reduce(s,form):
        out={}
        for i,c in form.items():
            j=s.canon.get(i,i); out[j]=out.get(j,0)+c
        return {i:c for i,c in out.items() if c}
def add(x,y,c=1):
    for i,v in y.items(): x[i]=x.get(i,0)+c*v
    return x
def clean(x): return {i:c for i,c in x.items() if c}
