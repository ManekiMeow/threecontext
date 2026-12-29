"""Every stored row of this part is rebuilt from the statement in REPORT.md, coefficient by coefficient, for all pair types of the model (13406 ordered types in 4924 orbits).
Used from the project: the stored rows and the names of the variables (evalmodel.py). Variables that are equal by a symmetry of a pair type (an exchange of the two events or of the two
other contexts maps the type to itself) are identified before the comparison. A row passes only if it is equal, as a linear form, to the statement for the class that is read off the row."""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review/paths')
from bench import *; from compare import Rows,rowclass,blockclasses,MOD; from orbits import images; from witness import five,clip34,clip4,capnum; from collections import defaultdict; from fractions import Fraction
M=Model(); REPS=set(M.reps)

# ---------------------------------------------------------------- entries of the pair matrices
# type T=(dest,edge,counts); vectors: 'i','j' (the two events), ('S',a,s) sum over the cell of context a with mask s (1 only i, 2 only j, 3 both), ('P',r,a,s) = P_cell f_r with r in 'ij'
def transforms(T):
    """images T' of T with the map of the labels"""
    dest,ed,n=T; sw=lambda n:tuple((b,a,m) for a,b,m in n)
    for flip in (0,1):
        q=sw(n) if flip else n; pos=[0,1,2]
        if flip and dest: q=(q[1],q[0],q[2]); pos=[1,0,2]
        for ex in ((0,1) if not dest else (0,)):
            q2=(q[0],q[2],q[1]) if ex else q; p2=[0,2,1] if ex else [0,1,2]
            mask=(lambda s,flip=flip:3-s if flip and s!=3 else s); ctx=(lambda a,pos=pos,p2=p2:p2[pos[a]]); ev=(lambda r,flip=flip:{'i':'j','j':'i'}[r] if flip else r)
            def m(v,mask=mask,ctx=ctx,ev=ev):
                if isinstance(v,str): return ev(v)
                return ('S',ctx(v[1]),mask(v[2])) if v[0]=='S' else ('P',ev(v[1]),ctx(v[2]),mask(v[3]))
            yield (dest,ed,q2),m
def name0(T,u,v):
    """name of 10 Re <u|v> for a representative T, following the definitions of evalmodel.py; None if the entry vanishes identically (orthogonal vectors)"""
    dest,ed,n=T; key=((0,dest),((0,1),) if ed else (),n); lab=[(a,s) for a in range(3) for s in (1,2,3) if n[a][s-1]]; pos={c:3+h for h,c in enumerate(lab)}; pn={}; k=3+len(lab)
    for (a,s) in lab:
        if a in (0,dest): continue
        for r in (0,1):
            if s>>r&1: pn['ij'[r],a,s]=k; k+=1
    col={'i':0,'j':dest}; A=lambda v:col[v] if isinstance(v,str) else v[1] if v[0]=='S' else v[2]      # context in which the vector lies
    if u==v:
        if isinstance(u,str): return (key,'ij'.index(u))
        if u[0]=='S': return (key,pos[u[1:]],pos[u[1:]])
        return (key,'norm','ij'.index(u[1]),pos[u[2:]])
    if isinstance(v,str) or (v[0]=='S' and not isinstance(u,str) and u[0]=='P'): u,v=v,u                  # order: event < S < P
    if isinstance(u,str) and isinstance(v,str): return (key,'x') if ed else None
    if isinstance(u,str):
        c=v[1:] if v[0]=='S' else v[2:]; r='ij'.index(u)
        if v[0]=='S': return (key,pos[c],r+1) if c[1]>>r&1 else None                                       # <f_r|S_cell>
        if v[1]==u: return (key,'norm',r,pos[c])                                                          # <f_r|P f_r> = |P f_r|^2
        return (key,'cross',c[0]) if c[1]==3 else None                                                    # <f_i|P f_j>, only the common cell contributes
    if u[0]=='S' and v[0]=='S':
        if A(u)==A(v): return None
        if u[2]&v[2]: return None                                                                         # both cells are neighbours of the same event: no edges between them
        a,b=sorted((pos[u[1:]],pos[v[1:]]),reverse=True); return (key,a,b)
    if u[0]=='S' and v[0]=='P':
        if u[1:]==v[2:]: return (key,pos[u[1:]],'ij'.index(v[1])+1)                                       # <S_cell|P_cell f> = <S_cell|f>
        if A(u)==A(v) or u[2]&v[3]: return None
        return (key,'entry',pn[v[1:]],pos[u[1:]])
    if u[2:]==v[2:]: return (key,'cross',u[2])
    if A(u)==A(v) or u[3]&v[3]: return None
    a,b=sorted((pn[u[1:]],pn[v[1:]]),reverse=True); return (key,'entry',a,b)
cache={}
def entry(T,u,v):
    """canonical variable of 10 Re <u|v> averaged over the pairs of type T"""
    k=(T,u,v)
    if k not in cache:
        c=[]
        for T2,m in transforms(T):
            if ((0,T2[0]),((0,1),) if T2[1] else (),T2[2]) in REPS: c.append(name0(T2,m(u),m(v)))
        assert c and len({x is None for x in c})==1; cache[k]=None if c[0] is None else min(c,key=repr)
    return cache[k]
def rname(T):
    for T2,m in transforms(T):
        k=((0,T2[0]),((0,1),) if T2[1] else (),T2[2])
        if k in REPS: return (k,'r')
# canonical names of the variables that occur in stored rows
inverse={}
for q in REPS:
    T=(q[0][1],int(bool(q[1])),q[2]); lab=[(a,s) for a in range(3) for s in (1,2,3) if q[2][a][s-1]]; V=['i','j']+[('S',)+c for c in lab]+[('P',r)+c for c in lab if c[0] not in q[0] for r in 'ij' if c[1]>>'ij'.index(r)&1]
    for a,u in enumerate(V):
        for v in V[:a+1]:
            x=name0(T,u,v)
            if x is not None:
                y=entry(T,u,v)
                if x in inverse: assert inverse[x]==y,(x,y,inverse[x])
                inverse[x]=y
def canon(form):
    out=defaultdict(int)
    for i,c in form.items():
        n=M.inv.get(i,'one') if i else 'one'
        if n!='one' and n[0]=='moment': assert n==('moment',(),(),()); n='one'
        if n!='one' and isinstance(n[0],tuple) and n[1]!='r': n=inverse[n]
        out[n]+=c
    return {k:v for k,v in out.items() if v}

# ---------------------------------------------------------------- the pair types
TYPES=[(q[0][1],int(bool(q[1])),n) for r in REPS for q in [r] for (_,_,n) in images(r)]; assert len(TYPES)==len(set(TYPES))==13406
def degrees(T):
    dest,ed,n=T; o=lambda a,s:n[a][s]+n[a][2]
    return ((o(1,0),o(2,0)),(o(1,1),o(2,1))) if not dest else ((o(1,0)+ed,o(2,0)),(o(0,1)+ed,o(2,1)))
DEG={T:degrees(T) for T in TYPES}; CLASSES=sorted({d for T in TYPES for d in DEG[T]}); rev=lambda d:d[::-1]; md=lambda d:min(d,rev(d))
EDGES=[T for T in TYPES if T[1]]; SAME=[T for T in TYPES if not T[0]]; ACROSS=[T for T in TYPES if T[0]]; NON=[T for T in ACROSS if not T[1]]
assert len({DEG[T] for T in EDGES})==len(EDGES)                                                                    # an edge type is determined by the two degree pairs
ETYPE={DEG[T]:T for T in EDGES}
class L(defaultdict):
    """linear form in canonical names"""
    def __init__(s): super().__init__(int)
    def put(s,name,c):
        if name is not None and c: s[name]+=c
        return s
    def done(s): return {k:v for k,v in s.items() if v}
def cells(T,a,r):
    """cells of context a that are adjacent to the event r"""
    return [(a,s) for s in (1,2,3) if T[2][a][s-1] and s>>'ij'.index(r)&1]
def S(T,a,r):
    """the vector S_X(r), X = context number a, as a list of labels (for an edge i~j the event j is one of the neighbours of i)"""
    v=[('S',)+c for c in cells(T,a,r)]
    if T[1] and r=='i' and a==1: v.append('j')
    if T[1] and r=='j' and a==0: v.append('i')
    return v
def P(T,a,r): return [('P',r)+c for c in cells(T,a,r)]                                                             # P_X f_r, X = context number a (third context, or one of the two others for a pair in one context)
def inner(f,T,U,V,c):
    for u in U:
        for v in V: f.put(entry(T,u,v),c)
    return f
en=lambda T:('energy',T[2])                                                                                        # E[1_T t_i z_ij]
flipT=lambda T:next(T2 for q,(T2,m) in enumerate(transforms(T)) if q==(1 if T[0] else 2))
var=lambda *a:('four',)+a
def swapname(dest,h,c,o,what):
    k=(h,c,o); return var('swap',dest,min(k,(h[::-1],c[::-1],o[::-1])) if what=='mix' else k,what)
def swapclass(T):
    dest,ed,n=T; d,e=DEG[T]; return (dest,e if not dest else (0,e[1]),(n[1][2],n[2][2]) if not dest else (n[2][2],),(clip34(d[0]),clip34(d[1])))
SW=defaultdict(list)
for T in TYPES: SW[swapclass(T)].append(T)
def normname(T):
    """E[1_T |<g_j|P_X|g_i>|^2], X = second context (pairs in one context) or third context (pairs in two contexts); naming rule of evalmodel.py"""
    dest,ed,n=T; d,e=DEG[T]; a=(n[1][2],n[2][2]) if not dest else (n[2][2],); label=(tuple(sorted((d,e))),a); flip=False
    if not dest: ex=(tuple(sorted((rev(d),rev(e)))),a[::-1]); flip=ex<label; label=min(label,ex)
    return var('norm',(dest,label),int(flip))
intra=lambda d,a,b:var('intra',d,min(a,b),max(a,b)); inter=lambda d,a,b:var('inter',*min((d,a,b),(rev(d),b,a))); pair=lambda d,e:tuple(sorted((d,e)))
PRESENT={d:sorted({five(*DEG[T][1]) for T in EDGES if DEG[T][0]==d}) for d in CLASSES}                              # classes of the neighbours of an event of degree pair d in the first other context
W5=defaultdict(list)                                                                                               # wedges: endpoint classes -> types with common neighbours in X
for T in SAME+NON:
    d,e=DEG[T]; m=T[2][1+T[0]][2]
    if m: W5[T[0],five(*(d if not T[0] else rev(d))),five(*(e if not T[0] else rev(e)))].append((m,T))
def lcmof(v):
    from math import lcm
    return lcm(*v)

# ---------------------------------------------------------------- the statements
def expected(k,l,c,r):
    """the statement for class c in the shape of the row; r only for the order of the columns of a block and the common denominator"""
    f=L()
    if l=='swapped.py:apply:83':
        dest,h,m,o=c; assert h[dest]==m[0]; f.put(swapname(dest,h,m,o,'norm'),10)
        for T in SW[c]: f.put(entry(T,'j','j'),-1)
        return f.done()
    if l=='swapped.py:apply:89':
        which='ABC'[r.index-FIRST[k,l]]
        if which!='C': f.put('one',-1)
        if which=='A':
            for T in EDGES: f.put(en(T),10*DEG[T][0][0])
            for T in SAME: inner(f,T,['j'],P(T,1,'i'),9*T[2][1][2])
            for q in SW:
                if q[0]==0 and q[2][0]: f.put(swapname(*q,'norm'),-90)
        if which=='B':
            for T in NON: inner(f,T,['j'],P(T,2,'i'),10*T[2][2][2])
            for q in SW:
                if q[0]==0 and q[2][0] and q[2][1]: f.put(swapname(*q,'mix'),-90)
        if which=='C':
            for T in EDGES: f.put(en(T),10*DEG[T][0][1])
            for T in SAME: inner(f,T,['j'],P(T,2,'i'),9*T[2][1][2])
            for q in SW:
                if q[0]==1 and q[2][0]: f.put(swapname(*q,'norm'),-100)
        return f.done()
    if l=='swapped.py:apply:77':
        dest,h,m,o=c; B=[[L() for _ in range(3)] for _ in range(3)]
        for T in SW[c]:
            B[0][0].put(entry(T,'j','j'),1); inner(B[0][1],T,['j'],S(T,1+dest,'i'),1)
            if not dest: inner(B[0][2],T,['j'],S(T,2,'i'),1)
        fl=lambda t:t[::-1]
        if m[0]: B[1][1].put(swapname(dest,h,m,o,'norm'),10)
        if not dest and m[1]: B[2][2].put(swapname(0,fl(h),fl(m),fl(o),'norm'),10)
        if not dest and m[0] and m[1]: B[1][2].put(swapname(0,h,m,o,'mix'),10)
        for a in range(3):
            for b in range(a): B[a][b]=B[b][a]
        ids=[0]+[a+1 for a,x in enumerate(m) if x]; return [[B[a][b].done() for b in ids] for a in ids]
    if l in ('swapped.py:apply:90','swapped.py:apply:91'):
        dest,h=c; common=l.endswith('90')
        for T in EDGES:                                                                                            # y first root (degree pair d), j second root (degree pair e)
            d,e=DEG[T]
            if (e if not dest else (0,e[0]))==h: f.put(en(T),2520*10*((d[0]-1 if not dest else d[1]) if common else 10-d[dest]))
        for q in SW:
            if q[:2]!=(dest,h): continue
            m=q[2][0]; n=h[dest]-m; w=9+dest
            if common:
                if m: assert 2520%m==0; f.put(swapname(*q,'norm'),-w*10*2520//m)
            elif n:
                assert 2520%n==0
                for T in SW[q]: f.put(entry(T,'j','j'),-w*2520//n); inner(f,T,['j'],S(T,1+dest,'i'),2*w*2520//n)
                if m: f.put(swapname(*q,'norm'),-w*10*2520//n)
        return f.done()
    if l=='swapped_twice.py:apply:43':
        for T in SAME: inner(f,T,['j'],P(T,2,'i'),9*T[2][1][2])
        for T in EDGES: f.put(en(T),10*DEG[T][0][1]); inner(f,T,S(T,1,'i'),P(T,2,'j'),-10)
        return f.done()
    if l=='swapped_twice.py:apply:42':
        d=c; cols=blockclasses(M,r); n=2+len(cols); B=[[L() for _ in range(n)] for _ in range(n)]
        for T in EDGES:
            if DEG[T][0]==d: inner(B[0][0],T,S(T,1,'i'),P(T,2,'j'),10)
        s=(1,3) if d<=rev(d) else (2,4); B[0][1].put(('twice',md(d),s if d!=rev(d) else (1,3)),1); B[1][1].put(('twice',md(d),(s[1],s[1]) if d!=rev(d) else (3,3)),1); used=set()
        for T in NON:                                                                                              # first root i, partner j in the context X, middle context Y = third context of T: deg(i) = (deg towards X, deg towards Y)
            if DEG[T][0]!=rev(d): continue
            a=2+cols.index((T[2][2][2],clip4(DEG[T][1][1]))); used.add(a); inner(B[0][a],T,['j'],S(T,2,'i'),10); inner(B[1][a],T,['j'],P(T,2,'i'),10); B[a][a].put(entry(T,'j','j'),10)
        assert used==set(range(2,n))
        for a in range(n):
            for b in range(a): B[a][b]=B[b][a]
        return [[B[a][b].done() for b in range(n)] for a in range(n)]
    if l=='pathcov.py:apply:30':
        d,e=c; T=ETYPE[c]; q=var('marked_energy',pair(d,e)); return [[{rname(T):1},{entry(T,'i','j'):1}],[{entry(T,'i','j'):1},{q:2}]]
    if l=='pathcov.py:apply:28':
        d,e=c; a=capnum(d); return {en(ETYPE[e,d]):a.numerator,var('marked_energy',pair(d,e)):-2*a.denominator}      # E[1_T t_j z_ij] is the energy of the exchanged type
    if l=='pathcov.py:apply:35':
        d,second=c; a=capnum(d); B=L(); H=L().put(('d19','half_second',md(d)),2); z=L(); t=L()
        for T in EDGES:
            if DEG[T][0]==d: B.put(var('marked_energy',pair(*DEG[T])),20); z.put(en(ETYPE[DEG[T][::-1]]),10)
        for T in SAME:
            if DEG[T][0]==d: t.put(entry(T,'i','i'),1)
        if not second:
            for q,v in B.items(): f.put(q,d[0]*v)
            for q,v in H.items(): f.put(q,-v)
        else:
            for q,v in z.items(): f.put(q,a.numerator*d[0]*v)
            for q,v in t.items(): f.put(q,-a.numerator*v)
            for q,v in B.items(): f.put(q,-a.denominator*d[0]*v)
            for q,v in H.items(): f.put(q,a.denominator*v)
        return f.done()
    if l=='pathcov.py:apply:63':
        B=[[L() for _ in range(3)] for _ in range(3)]
        for T in NON:
            d,e=DEG[T]; m=T[2][2][2]; K=('S',2,3); q=(tuple(sorted(((clip4(d[0]),clip4(d[1])),(clip4(e[0]),clip4(e[1]))))),m)
            if q!=c: continue
            B[0][0].put(rname(T),10*m); inner(B[0][1],T,['i','j'],[K],10); B[0][2].put(entry(T,K,K),10)
        for (a,b),s in {(1,1):0,(1,2):1,(2,2):2}.items(): B[a][b].put(var('pathcov',1,c,s),100)
        for a in range(3):
            for b in range(a): B[a][b]=B[b][a]
        return [[B[a][b].done() for b in range(3)] for a in range(3)]
    if l=='pathcov.py:apply:71':
        A,N,R=L(),L(),L()
        for d in CLASSES:                                                                                          # centre with degree pair d
            H=('d19','half_second',md(d)); A.put(H,4); N.put(H,4*d[1]); R.put(H,2*d[0]*d[1])
        for T in EDGES: d=DEG[T][0]; A.put(var('marked_energy',pair(*DEG[T])),2*20*d[1])
        for q in {(tuple(sorted(((clip4(d[0]),clip4(d[1])),(clip4(e[0]),clip4(e[1]))))),T[2][2][2]) for T in NON for d,e in [DEG[T]]}:
            for f0,s in ((A,0),(N,1),(R,2)): f0.put(var('pathcov',1,q,s),-100)
        return [[A.done(),N.done()],[N.done(),R.done()]]
    if l=='wedges.py:apply:57':
        d,e=c; T=ETYPE[c]; U=ETYPE[e,d]; q=pair(d,e); e2=lambda a,b:{var('edge2',a,b):2}
        G=[[{rname(T):1},{entry(T,'i','i'):1},{entry(T,'j','j'):1},{('d19','square',q):1}],[0,e2(d,e),{('d19','half_product',q):2},{en(T):1}],[0,0,e2(e,d),{en(U):1}],[0,0,0,{var('edge4',q):1}]]
        return [[G[min(a,b)][max(a,b)] for b in range(4)] for a in range(4)]
    if l=='wedges.py:apply:60':
        d,e,s=c; T=ETYPE[d,e]; return {entry(T,'ij'[s],'ij'[s]):10,var('edge2',*((e,d) if s else (d,e))):-18}
    if l=='wedges.py:apply:63': q=pair(*c); return {('d19','square',q):1,var('edge4',q):-1}
    if l=='wedges.py:apply:70':
        for T in EDGES:
            if DEG[T][0]==c: f.put(var('edge2',*DEG[T]),20)
        return f.put(('d19','half_second',md(c)),-2*c[0]).done()
    if l=='wedges.py:apply:82':
        d,cross=c; f.put(var('diag_mix',md(d)) if cross else var('diag',d),1)
        for a in PRESENT[d]:
            for b in PRESENT[rev(d) if cross else d]: f.put(inter(d,a,b) if cross else intra(d,a,b),-1)
        return f.done()
    if l=='wedges.py:apply:80': d,a,b,cross=c; assert a in PRESENT[d] and b in PRESENT[rev(d) if cross else d]; return {inter(d,a,b) if cross else intra(d,a,b):1}
    if l=='wedges.py:apply:85':
        d,a=c
        for T in EDGES:
            if DEG[T][0]==d and five(*DEG[T][1])==a: f.put(('d19','square',pair(*DEG[T])),10)
        for b in PRESENT[d]: f.put(intra(d,a,b),-1)
        for b in PRESENT[rev(d)]: f.put(inter(d,a,b),-1)
        return f.done()
    if l=='wedges.py:apply:90':
        d,a=c; f.put(intra(d,a,a),1)
        for T in EDGES:
            if DEG[T][0]==d and five(*DEG[T][1])==a: f.put(var('edge4',pair(*DEG[T])),-10)
        return f.done()
    if l in ('wedges.py:apply:130','wedges.py:apply:132'):
        dest,a,b=c; den=lcmof({m for m,T in W5[c]}); assert den==r.loc['den'] and (den==1)==(k=='E')
        for d in CLASSES:                                                                                          # centre with degree pair d; endpoint classes a (first context), b (the same or the second context)
            if a in PRESENT[d] and b in PRESENT[rev(d) if dest else d]: f.put(inter(d,a,b) if dest else intra(d,a,b),den)
            if not dest and a==b:
                for T in EDGES:
                    if DEG[T][0]==d and five(*DEG[T][1])==a: f.put(var('edge4',pair(*DEG[T])),-10*den)
        for m,T in W5[c]: f.put(normname(T),-(9+dest)*den//m)
        return f.done()
    if l=='wedges.py:apply:101':
        d=c; H=('d19','half_second',md(d)); cols=[(s,a) for s in (0,1) for a in PRESENT[rev(d) if s else d]]; n=2+len(cols); B=[[L() for _ in range(n)] for _ in range(n)]
        for T in SAME:
            if DEG[T][0]==d: B[0][0].put(rname(T),1); B[0][1].put(entry(T,'i','i'),1)
        B[1][1].put(H,2)
        for x,(s,a) in enumerate(cols,2):
            for T in EDGES:                                                                                        # side s=1: exchange the two other contexts, so the centre has degree pair rev(d)
                if DEG[T][0]==(rev(d) if s else d) and five(*DEG[T][1])==a: B[0][x].put(('d19','square',pair(*DEG[T])),10); B[1][x].put(en(T),10)
            for y,(s2,b) in enumerate(cols,2): B[x][y].put(intra(rev(d) if s else d,a,b) if s==s2 else inter(d,a,b) if not s else inter(d,b,a),1)
        for a in range(n):
            for b in range(a):
                if a<2 or b<2: B[a][b]=B[b][a]
        return [[B[a][b].done() for b in range(n)] for a in range(n)]
    raise ValueError(l)

if __name__=='__main__':
    import time; t0=time.time(); SR=Rows(M); FIRST={(k,l):R[0].index for k,l,R in SR.R}; bad=0
    for k,l,R in SR.R:
        ok=0; classes=set(); terms=0
        for r in R:
            c=SR.cls[r.kind,r.index]; want=expected(k,l,c,r); have=[[canon(e) for e in q] for q in r.form] if k=='G' else canon(r.form)
            if k=='G': want=[[canon0 for canon0 in q] for q in want]
            if have==want: ok+=1
            else:
                bad+=1
                if bad<6: print('DIFFERENT',k,l,c,str(have)[:300],'|',str(want)[:300])
            classes.add(repr(c)); terms+=sum(len(e) for q in r.form for e in q) if k=='G' else len(r.form)
        print('%s %-27s rows %5d  equal to the statement %5d  different classes %5d  terms %7d'%(k,l,len(R),ok,len(classes),terms),flush=True)
    print('rows that differ:',bad,'%.0fs'%(time.time()-t0)); import resource; print(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB')
