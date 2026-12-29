"""Names of the variables: pair types, their symmetries and the variables that belong to them (own code; used by symbolic.py and pertype.py)"""
import sys; W0='/tmp/claude-0/s/787916103361/scratchpad/review'; sys.path[:0]=[W0,W0+'/words']
from bench import *
M=Model(); ids=M.ids
class Form(dict):
    def plus(s,o,c=1):
        for i,x in o.items(): s[i]=s.get(i,0)+c*x
        return s
def lin(*t):
    f=Form()
    for c,g in t: f.plus(g,c)
    return f
clean=lambda f:{i:c for i,c in f.items() if c}
def var(*name): return Form({ids[name]:1})
ZERO=Form()
# ------------------------------------------------------------------ pair types: orbits under exchange of the two events and of the two other contexts
flipc=lambda z:(z[1],z[0],z[2])
def flip(t):
    c,e,n=t
    return (c,e,(n[0],flipc(n[1]),flipc(n[2]))) if c[1]==0 else (c,e,(flipc(n[1]),flipc(n[0]),flipc(n[2])))
def exch(t): c,e,n=t; return (c,e,(n[0],n[2],n[1]))
def degs(t):
    c,e,n=t; return [tuple(n[a][i]+n[a][2]+(1 if e and a==c[1-i] else 0) for a in range(3) if a!=c[i]) for i in (0,1)]
TYPE={}                                   # type -> (representative, flipped, exchanged), the operations in the order identity, exchange, flip, both
for r in sorted(M.reps):
    for f in (0,1):
        for x in ((0,1) if r[0][1]==0 else (0,)):
            t=r
            if x: t=exch(t)
            if f: t=flip(t)
            if t not in TYPE: TYPE[t]=(r,f,x)
            else: assert TYPE[t][0]==r
SAME=[t for t in TYPE if t[0]==(0,0)]; EDGE=[t for t in TYPE if t[1]]
print('types',len(TYPE),'same context',len(SAME),'edges',len(EDGE),'orbits',len(M.reps))
def lab(t):
    """name of the same-context pair type used by the variables 'four', and the numbers of the variables for context B and context C (definition in evalmodel.py)"""
    d,e=degs(t); a=(t[2][1][2],t[2][2][2]); L=(tuple(sorted((d,e))),a); X=(tuple(sorted((d[::-1],e[::-1]))),a[::-1]); sw=X<L; own=X==L; return min(L,X),int(sw),int(not sw and not own)
# the variable (label, number) determines the orbit of (type, context B or C): two different averages never share a variable
orb={}
for t in SAME:
    k,b,c=lab(t)
    for slot,num in ((0,b),(1,c)):
        o=frozenset([(t,slot),(flip(t),slot),(exch(t),1-slot),(flip(exch(t)),1-slot)]); orb.setdefault((k,num),set()).add(o)
assert all(len(v)==1 for v in orb.values()); print('variables norm/path_mix: one orbit each,',len(orb))
D=sorted({degs(t)[0] for t in SAME}); assert len(D)==44; rev=lambda d:d[::-1]; mn=lambda d:min(d,d[::-1])
def layout(rep):
    """numbers of the vectors of evalmodel.py: psi, f_i, f_j, sums over the cells, projections of f_i, f_j onto the cells"""
    c,e,n=rep; L=[(a,m) for a in range(3) for m in (1,2,3) if n[a][m-1]]; pos={x:3+i for i,x in enumerate(L)}; v=3+len(L); pr={}
    for (a,m) in L:
        if a in (0,c[1]): continue
        for s in (0,1):
            if m>>s&1: pr[s,a,m]=v; v+=1
    return pr
def column(t):
    """10 Re <f_j|B f_i>, 10 Re <f_j|C f_i>, 10 Re <C f_j|B f_i>, 10 Re <B f_j|C f_i>, 100 p_i p_j, summed over the pairs of type t (weight 1/540)"""
    rep,f,x=TYPE[t]; n=t[2]; pr=layout(rep); ctxt=lambda a:(3-a) if x else a; root=lambda s:s^f          # context a (1 or 2) of t is context ctxt(a) of the representative
    both=lambda a:var(rep,'cross',ctxt(a)) if n[a][2] else ZERO
    def cross(a,b):                       # 10 Re <P_a f_j | P_b f_i>, a and b the two other contexts: only cells that belong to one root alone contribute
        if not n[a][1] or not n[b][0]: return ZERO
        u=pr[root(1),ctxt(a),1<<root(1)]; v=pr[root(0),ctxt(b),1<<root(0)]; return var(rep,'entry',max(u,v),min(u,v))
    return [both(1),both(2),cross(2,1),cross(1,2),lin((2,var('four','product',(0,lab(t)[0]))))]
