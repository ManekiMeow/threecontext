"""Exact comparison: every stored row of the part "base" against a form written down from the statement in REPORT.md with the entries of entries.py.
Two forms are compared as integer vectors, up to a factor for equations (the code keeps one of several proportional equations), after replacing every variable by the
representative of its class under the symmetries of the pair type (these classes are the content of line identify:104, which is checked first).
usage: check_forms.py [line ...]"""
import time; T0=time.time()
from entries import *
from math import gcd
from itertools import permutations,combinations,product
from collections import defaultdict
from bench import Model
M=Model(); E=Entries(M); LINES=M.lines(); BYROOT=defaultdict(list)
for t in E.types: BYROOT[t[0][1],degree(t,0)].append(t)
def norm(f,sign=True):
    f=clean(f)
    if not f: return ()
    it=sorted(f.items()); g=0
    for _,v in it: g=gcd(g,v)
    if sign and it[0][1]<0: g=-g
    return tuple((i,v//g) for i,v in it)
eq=lambda x,y:norm(E.reduce(x))==norm(E.reduce(y))
same=lambda x,y:E.reduce(x)==E.reduce(y)                                         # inequalities and Gram entries: also the factor
def pairtype(s):
    a,b,c=s[len('pair '):].split('=')[1:]; return (eval(a.rsplit(' ',1)[0]),eval(b.rsplit(' ',1)[0]),eval(c))
def neighbours(t,a):
    """vectors whose sum is S_a(i), the sum of f_y over the neighbours y of the first root in context a"""
    return [('S',b,m) for b,m in cells(t) if b==a and m&1]+([F1] if t[1] and t[0][1]==a else [])
def proj(t,s,a):
    """vectors whose sum is P_a f_i (s=0) or P_a f_j (s=1), a the context of neither root"""
    assert a not in t[0]; return [('P',)+q for q in projections(t) if q[0]==s and q[1]==a]
def inner(t,L,R,out=None,c=1):
    out={} if out is None else out
    for u in L:
        for v in R: add(out,E.ip(t,u,v),c)
    return out
REPORT=[]
def done(line,n,bad,note=''):
    REPORT.append((line,n,bad)); print('%-34s rows %6d of %6d  different %d  %s  %.0fs'%(line[0]+' '+line[1],n,LINES[line],bad,note,time.time()-T0),flush=True)
# ------------------------------------------------------------------ rows of a single pair type
def single():
    # identify:104
    l=('E','projections.py:identify:104'); R=M.rows(*l); bad=0; classes_=set()
    for r in R:
        v=list(r.form.items()); bad+=not(len(v)==2 and sorted(c for _,c in v)==[-1,1] and E.canon.get(v[0][0],v[0][0])==E.canon.get(v[1][0],v[1][0])); classes_.add(tuple(sorted(i for i,_ in v)))
    # the equations of the line connect each class completely
    par={}
    def find(x):
        while par.get(x,x)!=x: x=par[x]
        return x
    for x,y in classes_: par[find(x)]=find(y)
    for r in M.rows('E','projections.py:through_cell:265'):                      # equal equations are kept only once, under the later line
        if len(r.form)==2: x,y=r.form; par[find(x)]=find(y)
    full=all(find(k)==find(v) for k,v in E.canon.items()); done(l,len(R),bad,'together with through_cell:265 the classes are generated completely: %s'%full)
    for l,f in ((('I','model.py:profile:130'),lambda t:[E.freq(t)]),(('I','model.py:profile:131'),lambda t:mass(E.ip(t,F0,F0),t,1)),(('I','model.py:profile:132'),lambda t:mass(E.ip(t,F1,F1),t,1)),
                (('I','model.py:profile:141'),lambda t:[x for a,m in cells(t) for x in mass(E.ip(t,('S',a,m),('S',a,m)),t,t[2][a][m-1])]),(('I','model.py:profile:156'),rest),(('E','model.py:profile:159'),rowsums),(('I','projections.py:pair_block:112'),far)):
        R=M.rows(*l); by=defaultdict(list)
        for r in R: by[r.loc['name'] if 'name' in r.loc else (r.loc['c'],r.loc['edges'],r.loc['counts'])].append(r)
        bad=n=0
        for t in M.reps:
            mine=[E.reduce(x) for x in f(t)]; theirs=[E.reduce(r.form) for r in by.get(t,[])]
            if l[0]=='E': mine={norm(x) for x in mine if x}; theirs=[norm(x) for x in theirs]; bad+=sum(x not in mine for x in theirs); n+=len(theirs)
            else: n+=len(theirs); bad+=sorted(map(sorted,(x.items() for x in mine)))!=sorted(map(sorted,(x.items() for x in theirs)))
        assert n==len(R); done(l,n,bad)
    # Gram block of a pair
    l=('G','model.py:profile:160'); R=M.rows(*l); bad=0; seen=set(); sizes=defaultdict(int)
    for r in R:
        t=r.loc['name']; L=vectors(t); seen.add(t); sizes[len(L)]+=1; ok=len(L)==len(r.form)
        for x,u in enumerate(L):
            for y,v in enumerate(L): ok=ok and same(r.form[x][y],E.ip(t,u,v))
        bad+=not ok
    done(l,len(R),bad,'every named type once: %s, sizes %d to %d'%(seen==set(M.reps),min(sizes),max(sizes)))
    l=('G','projections.py:edge_energies:274'); R=M.rows(*l); bad=0; seen=set()
    for r in R:
        t=pairtype(r.loc['p']); seen.add(t); e={M.ids['energy',t[2]]:1}; bad+=not (t[1] and same(r.form[0][0],E.ip(t,F1,F1)) and same(r.form[0][1],E.ip(t,F0,F1)) and same(r.form[1][0],E.ip(t,F0,F1)) and same(r.form[1][1],e) and len(r.form)==2)
    done(l,len(R),bad,'every adjacent type once: %s'%(seen=={t for t in E.types if t[1]}))
    l=('I','projections.py:edge_energies:275'); R=M.rows(*l); bad=0
    for r in R: t=pairtype(r.loc['p']); bad+=not (t[1] and same(r.form,add(dict(E.ip(t,F0,F0)),{M.ids['energy',t[2]]:1},-1)))
    done(l,len(R),bad)
def mass(x,t,n): return [dict(x),add({i:10*n*c for i,c in E.freq(t).items()},x,-9)]
def rest(t):
    out=[]
    for a in range(3):
        x={i:10*c for i,c in E.freq(t).items()}
        for s in (0,1):
            if t[0][s]==a: add(x,E.ip(t,PSI,('f',s)),-1)
        for b,m in cells(t):
            if b==a: add(x,E.ip(t,PSI,('S',b,m)),-1)
        x=clean(x); out+=mass(x,t,10-t[0].count(a)-sum(t[2][a]))
    return out
def rowsums(t):
    """10 p_i = sum over the neighbours of i in a context a of 10 Re<f_i|f_y>"""
    out=[]
    for a in range(3):
        for s in (0,1):
            if t[0][s]!=a:
                x=dict(E.ip(t,PSI,('f',s)))
                for v in [('S',b,m) for b,m in cells(t) if b==a and m>>s&1]+([('f',1-s)] if t[1] and t[0][1-s]==a else []): add(x,E.ip(t,('f',s),v),-1)
                out.append(clean(x))
    return out
def far(t):
    if t[0]!=(0,0) or sum(common(t)): return []
    return [add(add({i:10*c for i,c in E.freq(t).items()},E.ip(t,('f',s),('f',s)),-9),E.ip(t,('f',1-s),('f',1-s)),-1) for s in (0,1)]
# ------------------------------------------------------------------ sums over all partners of a first root of class d
def lead(t):
    """psi, f_i, S_B, S_C, P_B f_i, P_C f_i as sums of vectors of the pair (None: not available)"""
    dest=t[0][1]; return [[PSI],[F0],neighbours(t,1),neighbours(t,2),None if dest==1 else proj(t,0,1),proj(t,0,2)]
def common_block(d,dest,cache={}):
    if (d,dest) not in cache:
        top=[[{} for _ in range(6)] for _ in range(6)]
        for t in BYROOT[dest,d]:
            L=lead(t)
            for x in range(6):
                for y in range(6):
                    if L[x] is not None and L[y] is not None: inner(t,L[x],L[y],top[x][y])
        cache[d,dest]=[[clean(z) for z in w] for w in top]
    return cache[d,dest]
def column(t,x):
    """10 Re<v_x|f_j>, v_x the x-th leading vector"""
    L=lead(t)[x]
    if L is None: L=[F0]                                                         # <P_B f_i|f_j> = <f_i|f_j> for j in B
    return inner(t,L,[F1])
def grouped():
    l=('E','projections.py:grouped:171'); R=M.rows(*l); bad=0
    for r in R:
        d,x,y=r.loc['d'],r.loc['i'],r.loc['j']; bad+=not(x!=4 and y!=4 and eq(r.form,add(dict(common_block(d,1)[x][y]),common_block(d,0)[x][y],-1)))
    done(l,len(R),bad)
    l=('E','projections.py:grouped:173'); R=M.rows(*l); bad=0
    for r in R:
        d,x,dest=r.loc['d'],r.loc['i'],r.loc['dest']; f=dict(common_block(d,0)[x][0])
        for t in BYROOT[dest,d]: add(f,column(t,x),-(9 if dest==0 else 10))
        if dest==0: add(f,common_block(d,0)[x][1],-1)
        bad+=not eq(r.form,f)
    done(l,len(R),bad)
    l=('G','projections.py:grouped:177'); R=M.rows(*l); bad=0; seen=set(); most=0
    for r in R:
        d,dest=r.loc['d'],r.loc['dest']; seen.add((d,dest)); col=defaultdict(lambda:[{} for _ in range(6)])
        for t in BYROOT[dest,d]:
            c=col[t[1],common(t),degree(t,1)]
            for x in range(1,6): add(c[x-1],column(t,x),9 if dest==0 else 10)
            add(c[5],E.ip(t,F1,F1),9 if dest==0 else 10)
        top=[[common_block(d,0)[x][y] for y in range(1,6)] for x in range(1,6)]; bad+=not arrow(r.form,top,list(col.values())); most=max(most,len(r.form))
    done(l,len(R),bad,'every class and context once: %s, largest %d'%(seen=={(d,s) for d in classes() for s in (0,1)} and len(R)==88,most))
    l=('E','projections.py:sum_projections:188'); R=M.rows(*l); bad=0; seen=set()
    for r in R:
        d,a,b,u=r.loc['d'],r.loc['a'],r.loc['b'],r.loc['use_projection']; f={}; seen.add((d,a,b,u))
        for t in BYROOT[0,d]: L=proj(t,0,a) if u else neighbours(t,a); inner(t,L,proj(t,1,b),f,9); inner(t,L,[PSI],f,-1)
        bad+=not(a!=b and eq(r.form,f))
    done(l,len(R),bad)
def arrow(form,top,cols):
    """form = [[top, columns],[columns^T, diagonal]] up to the order of the columns; cols: lists (entries against the leading vectors, squared norm)"""
    n=len(top); m=len(form)-n; f=lambda x:tuple(sorted(E.reduce(x).items()))
    if m!=len(cols) or any(f(form[x][y])!=f(top[x][y]) for x in range(n) for y in range(n)): return False
    if any(form[n+x][n+y] for x in range(m) for y in range(m) if x!=y) or any(form[x][n+y]!=form[n+y][x] for x in range(n) for y in range(m)): return False
    return sorted(tuple(f(form[x][n+y]) for x in range(n))+(f(form[n+y][n+y]),) for y in range(m))==sorted(tuple(f(z) for z in c) for c in cols)
# ------------------------------------------------------------------ triples (i, j, z), z in a cell of the pair (i, j)
def triples():
    l=('E','projections.py:through_cell:267'); R=M.rows(*l); bad=0; seen=defaultdict(set); store={}
    for r in R:
        k=dest,a,d,mask=r.loc['dest'],r.loc['a'],r.loc['d'],r.loc['mask']
        if k not in store: store[k]=[norm(E.reduce(x)) for x in triple_rows(*k)]
        f=norm(E.reduce(r.form)); bad+=f not in store[k]; seen[k].add(f)
    want={(dest,a,d,m) for d in classes() for dest,a in ((0,1),(0,2),(1,2)) for m in (1,3)}; done(l,len(R),bad,'parameter sets %d of %d'%(len(seen),len(want)))
    l=('E','projections.py:through_cell:265'); R=M.rows(*l); bad=0; par={}
    for r in R:                                                                  # z in the common cell T of context B: list of the pair (i,j) against the list of (j,i)
        t=pairtype(r.loc['p']); u=rename(t,1,0)[0]; S,P,Q=('S',1,3),('P',0,1,3),('P',1,1,3); assert t[0]==(0,0) and t[2][1][2]; w=lambda t:[E.freq(t),E.ip(t,F0,F0),E.ip(t,S,S),E.ip(t,F0,S),E.ip(t,P,P),E.ip(t,F1,S),E.ip(t,P,Q),E.ip(t,Q,Q),E.ip(t,F1,F1)]
        i=r.loc['idx']; x=[0,8,2,5,7,3,6,4,1].index(i); a,b=w(t)[x],w(u)[i]; f=E.reduce(r.form); v=sorted(r.form.items()); n=t[2][1][2] if x in (0,1,8) else 1
        bad+=not (a==b and not f and len(v)==2 and v[0][1]==-v[1][1] and abs(v[0][1])==n and {E.canon.get(k,k) for k,_ in v}==set(a))
    done(l,len(R),bad,'n*(first variable - second variable), both in the class of the entry x of the list')
def triple_rows(dest,a,d,mask):
    """i in A of class d, z in context a, z ~ i, j in A (dest 0) or B (dest 1); mask 3: j ~ z, mask 1: j not adjacent to z.  Two countings of the sums over j and z of
    1, 10p_i, 10p_z, X_iz, 10|P_z f_i|^2 and, for mask 3, X_jz, 10 Re<P_z f_i|P_z f_j>;  X_uv = 10 Re<f_u|f_v>"""
    out=[{} for _ in range(7)]; m=9 if dest==0 else 10
    for t in BYROOT[dest,d]:                                                     # first the pair (i,j)
        n=t[2][a][mask-1]
        if not n: continue
        S=('S',a,mask); P=('P',0,a,mask); L=[{i:n*c for i,c in E.freq(t).items()},{i:n*c for i,c in E.ip(t,F0,F0).items()},E.ip(t,S,S),E.ip(t,F0,S),E.ip(t,P,P)]
        if mask==3: L+=[E.ip(t,F1,S),E.ip(t,P,('P',1,a,3))]
        for x,y in zip(out,L): add(x,y,-m)
    # first the pair (i,z), z called to context B: if a = C exchange the names B and C, then i has the class d reversed and j lies in A or in the third context
    for t in BYROOT[1,d if a==1 else d[::-1]]:
        if not t[1]: continue
        k=degree(t,1)[0 if dest==0 else 1]                                       # neighbours of z in the context of j
        n=k-(dest==0) if mask==3 else 10-k; e={M.ids['energy',t[2]]:1}; L=[E.freq(t),E.ip(t,F0,F0),E.ip(t,F1,F1),E.ip(t,F0,F1),e]
        for x,y in zip(out,L): add(x,y,10*n)
        if mask==3:
            add(out[5],E.ip(t,F1,F1),10); add(out[6],E.ip(t,F0,F1),10)
            if dest==0: add(out[5],E.ip(t,F0,F1),-10); add(out[6],e,-10)
    return [clean(x) for x in out]
# ------------------------------------------------------------------ second projections
def twice():
    l=('G','twice_split:arrow:29'); R=M.rows(*l); by=defaultdict(list); bad=0
    for r in sorted(R,key=lambda r:r.index): by[r.loc['d']].append(r)
    for d,Q in by.items():
        sym=d[0]==d[1]; assert d<=d[::-1] and len(Q)==(2 if sym else 3)
        def var(x,y):
            """averages of 10 Re<v_x|v_y> that the pairs do not give: x, y in 1..8, exchange of B and C: 1-2, 3-4, 5-6, 7-8"""
            z=tuple(sorted((x,y))); s={1:2,2:1,3:4,4:3,5:6,6:5,7:8,8:7}
            if sym: z=min(z,tuple(sorted((s[x],s[y]))))
            return {M.ids['twice',d,z]:1}
        # v_0..v_8 = f_i, S_B, S_C, P_B f_i, P_C f_i, P_C S_B, P_B S_C, P_C P_B f_i, P_B P_C f_i
        G=[[{} for _ in range(9)] for _ in range(9)]; B0=common_block(d,0)
        for x in range(5):
            for y in range(5): G[x][y]=B0[x+1][y+1]
        for X,W in ((1,(1,3)),(2,(2,4))):                                        # X = B, C; W = S_X, P_X f_i
            h={}
            for t in BYROOT[1,d if X==1 else d[::-1]]:
                if t[1]: inner(t,neighbours(t,1),proj(t,1,2),h,10)               # sum over j in X, j ~ i, of <S_X|P_Y f_j> = |P_Y S_X|^2
            for x in W:
                for y in W: v=clean(h) if x==y==X else var(x,y); G[x][y+4]=G[y+4][x]=G[x+4][y+4]=v
        for x in (5,7):
            for y in (6,8): G[x][y]=G[y][x]=var(x,y)
        col=defaultdict(lambda:[{} for _ in range(10)])
        for t in BYROOT[0,d]:
            c=col[tuple(min(2,z) for z in common(t)[1:]),degree(t,1)]; L=[[F0],neighbours(t,1),neighbours(t,2),proj(t,0,1),proj(t,0,2)]
            for x in range(5): inner(t,L[x],[F1],c[x],9)
            for x,w,Y in ((5,1,2),(6,2,1),(7,3,2),(8,4,1)): inner(t,L[w],proj(t,1,Y),c[x],9)      # <P_Y w|f_j> = <w|P_Y f_j>
            add(c[9],E.ip(t,F1,F1),9)
        ok=arrow(Q[0].form,G,list(col.values())+[[G[x][0] for x in range(9)]+[G[0][0]]])
        for r,X in zip(Q[1:],(1,2)):
            Y=3-X; I=[0,X,Y,X+2,Y+2,X+4,Y+4,Y+6]                                  # f_i, S_X, S_Y, P_X f_i, P_Y f_i, P_Y S_X, P_X S_Y, P_X P_Y f_i
            col=defaultdict(lambda:[{} for _ in range(9)])
            for t in BYROOT[1,d if X==1 else d[::-1]]:                           # j in X, called B
                c=col[bool(t[1]),common(t)[2]]; SX,SY,PY=neighbours(t,1),neighbours(t,2),proj(t,0,2)
                for x,v in enumerate((([F0],[F1]),(SX,[F1]),(SY,[F1]),([F0],[F1]),(PY,[F1]),(SX,proj(t,1,2)),(SY,[F1]),(PY,[F1]),([F1],[F1]))): inner(t,v[0],v[1],c[x],10)
            ok=ok and arrow(r.form,[[G[x][y] for y in I] for x in I],list(col.values()))
        bad+=not ok
    done(l,len(R),bad,'classes %d, all with d <= reversed d: %s'%(len(by),set(by)=={d for d in classes() if d<=d[::-1]}))
# ------------------------------------------------------------------ moments of up to four events
def mkey(c,e,m,cache={}):
    """variable of the average of 1(adjacency of x_1..x_n is exactly e) * mark: the only name in the model among all relabellings of vertices and contexts"""
    e=frozenset(frozenset(x) for x in e); k=(tuple(c),e,tuple(sorted(m)))
    if k not in cache:
        out=set(); n=len(c)
        for q in permutations(range(n)):                                         # old vertex q[x] becomes x
            inv={v:x for x,v in enumerate(q)}
            for col in permutations(range(3)):
                z=('moment',tuple(col[c[v]] for v in q),tuple(sorted(tuple(sorted(inv[v] for v in x)) for x in e)),tuple(sorted(inv[v] for v in m)))
                if z in M.ids: out.add(M.ids[z])
        assert len(out)==1,(c,e,m,out); cache[k]=out.pop()
    return cache[k]
def patterns(c,e,a):
    """adjacency sets of a further event of context a that create no triangle"""
    o=[v for v in range(len(c)) if c[v]!=a]; e={frozenset(x) for x in e}
    return [s for k in range(len(o)+1) for s in combinations(o,k) if not any(frozenset(x) in e for x in combinations(s,2))]
def exchange():
    l=('E','model.py:exchange:107'); R=M.rows(*l); bad=0
    for r in R:
        c,e,a,m=r.loc['c'],r.loc['edges'],r.loc['a'],r.loc['m']; n=len(c); f={mkey(c,e,m):1}
        for s in patterns(c,e,a): add(f,{mkey(c+(a,),e+tuple((v,n) for v in s),m):1},-1)
        bad+=norm(f)!=norm(r.form)
    done(l,len(R),bad)
    l=('E','model.py:exchange:109'); R=M.rows(*l); bad=0
    for r in R:
        c,e,a=r.loc['c'],r.loc['edges'],r.loc['a']; n=len(c); f={mkey(c,e,()):10}
        for v in range(n):
            if c[v]==a: add(f,{mkey(c,e,(v,)):1},-1)
        for s in patterns(c,e,a): add(f,{mkey(c+(a,),e+tuple((v,n) for v in s),(n,)):1},-(10-c.count(a)))
        bad+=norm(f)!=norm(r.form)
    done(l,len(R),bad)
    l=('E','model.py:exchange:116'); R=M.rows(*l); bad=0
    for r in R:
        c,e,a,i=r.loc['c'],r.loc['edges'],r.loc['a'],r.loc['i']; n=len(c); f={mkey(c,e,(i,)):1}; assert c[i]!=a
        for v in range(n):
            if c[v]==a and (min(i,v),max(i,v)) in e: add(f,{mkey(c,e,(i,v)):1},-1)
        for s in patterns(c,e,a):
            if i in s: add(f,{mkey(c+(a,),e+tuple((v,n) for v in s),(i,n)):1},-(10-c.count(a)))
        bad+=norm(f)!=norm(r.form)
    done(l,len(R),bad)
    pats=defaultdict(set)
    for q in M.ids:
        if q[0:1]==('moment',): pats[q[1:3]].add(M.ids[q])
    l=('I','model.py:exchange:91'); R=M.rows(*l); done(l,len(R),sum(r.form!={mkey(*k,()):1} for r in R for k in [(r.loc['c'],r.loc['edges'])]),'patterns %d'%len(pats))
    l=('I','model.py:exchange:93'); R=M.rows(*l); bad=0
    for r in R:
        c,e=r.loc['c'],r.loc['edges']; ok=False
        for v in range(len(c)): x,y=mkey(c,e,(v,)),mkey(c,e,()); ok=ok or r.form in ({x:1},{y:10,x:-9})
        bad+=not ok
    done(l,len(R),bad)
    l=('I','model.py:exchange:96'); R=M.rows(*l); bad=0
    for r in R:
        c,e,i,j=r.loc['c'],r.loc['edges'],r.loc['i'],r.loc['j']; s=add({mkey(c,e,(i,)):1},{mkey(c,e,(j,)):1}); x={mkey(c,e,(i,j)):2}; bad+=not(((i,j) in e) and dict(r.form) in (add(dict(s),x),add(dict(s),x,-1)))
    done(l,len(R),bad)
def expand(c,e,m,terms,fac=1,out=None):
    """sum over y_1..y_k, y_h in the cell terms[h] of the first two events (repetitions allowed), of the average of 1(pattern)*mark:  forms in the moments.
    Own version: choose the set partition of the y's together with the marked events first, then the adjacency of the distinct new events."""
    out={} if out is None else out; n=len(c)
    def cell(c,e,v): return (c[v],sum(1<<s for s in (0,1) if (s,v) in e))
    def rec(c,e,h,fac):
        if h==len(terms): add(out,{mkey(c,e,m):fac}); return
        for v in range(2,len(c)):
            if cell(c,e,v)==terms[h]: rec(c,e,h+1,fac)
        a,mask=terms[h]; k=len(c)
        for s in patterns(c,e,a):
            if sum(1<<v for v in s if v<2)==mask: rec(c+(a,),e+tuple((v,k) for v in s),h+1,fac*(10-c.count(a)))
    rec(tuple(c),tuple(e),0,fac); return out
def link():
    l=('E','model.py:link:191'); R=M.rows(*l); bad=0; shapes=defaultdict(int)
    by=defaultdict(list)
    for t in E.types: by[t[0],t[1]].append(t)
    for r in R:
        c,e,d,ee,m,idx,terms=[r.loc[k] for k in ('c','edges','d','e','m','indices','terms')]; new=d[2:]; f=expand(d,ee,m,terms,(10-c.count(new[0]) if new else 1)*(10-c.count(new[1]) if len(new)>1 else 1))
        cell=[(d[v],sum(1<<s for s in (0,1) if (s,v) in ee)) for v in range(2,len(d))]                                 # cells of the marked further events
        vec=lambda q:F0 if q==0 else F1 if q==1 else ('S',)+cell[q-2]
        assert len(new)<2 or new[0]!=new[1]
        for t in by[c,e]:
            w=1
            for a,x in terms: w*=t[2][a][x-1]
            if not w or any(not t[2][a][x-1] for a,x in cell): continue
            add(f,E.freq(t) if not m else E.ip(t,vec(m[0]),vec(m[-1])),-w)
        bad+=not eq(r.form,f); shapes[len(d),len(terms),len(m)]+=1
    done(l,len(R),bad,'(number of events, further factors, marks): %s'%dict(shapes))
if __name__=='__main__':
    want=sys.argv[1:] or ['single','grouped','triples','twice','exchange','link']
    for w in want: globals()[w]()
    print('lines',len(REPORT),'rows',sum(n for _,n,_ in REPORT),'different',sum(b for _,_,b in REPORT)); import resource; print(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB')
