"""Numerical confirmation of the witnesses of REPORT.md on formal configurations.  For every row of the part "base" that is not trivially zero the value M.value(row,x),
x = the averages of evalmodel.py, is compared with a direct computation from the vectors f_1..f_30.  The vectors are built here from the matrix F alone, F = U diag(w) U^*,
as f_k = |diag(w)|^(1/2) U^* e_k in C^30 with the indefinite product <x|y> = x^* J y, J = diag(sign w); projections are the matrices sum_y f_y f_y^* J / p_y.
Equations are compared side by side: the partial sum of a row over the variables of every single pair type is compared with the contribution of the pairs of this type.
usage: check_num.py OUT.pkl SECONDS source ...    source: graphs2.txt:k-l  graphs.txt:k-l (stored graphs)  or  FILE.pkl (graphs of gen_graphs.py)
       check_num.py summary OUT1.pkl OUT2.pkl ..."""
import time; T0=time.time()
from check_forms import *; import numpy as np, pickle, os, itertools
from bench import config,R10
TOL=1e-9
class Vectors:
    """everything directly from the vectors f_k"""
    def __init__(s,cfg):
        s.F,s.p,s.adj,s.ctx=np.array(cfg.F),np.real(np.diag(cfg.F)).copy(),np.array(cfg.adj),cfg.ctx; w,U=np.linalg.eigh(s.F); s.J=np.sign(w)*(abs(w)>1e-14); s.V=(np.sqrt(abs(w))[:,None]*U.conj().T)    # columns f_k
        assert abs(s.V.conj().T@(s.J[:,None]*s.V)-s.F).max()<1e-12
        s.psis=[s.V[:,c].sum(1) for c in s.ctx]; s.psi=s.psis[0]
        s.one=[np.outer(s.V[:,k],s.V[:,k].conj()*s.J)/s.p[k] for k in range(30)]; s.P=[sum(s.one[k] for k in c) for c in s.ctx]
        for a in range(3): assert abs(s.gram(np.array([s.psi,s.psis[a]]))-1).max()<1e-12 and abs(s.P[a]@s.P[a]-s.P[a]).max()<1e-10
        for i in range(30):
            for j in range(30):
                if i!=j and not s.adj[i,j]: assert s.F[i,j]==0
        assert not ((s.adj@s.adj.astype(int)>0)&s.adj).any()                    # no triangle
    def gram(s,L): L=np.array(L); return np.real(L.conj()@(s.J[:,None]*L.T))
    def ip(s,x,y): return np.vdot(x,s.J*y)
    def pairs(s):
        """order (A,B,C), i in A, j in A or B, type, cells"""
        for o in permutations(range(3)):
            D=[s.ctx[a] for a in o]
            for i in D[0]:
                for dest in (0,1):
                    for j in D[dest]:
                        if i==j: continue
                        cl={}
                        for a in range(3):
                            for y in D[a]:
                                if y not in (i,j):
                                    m=int(s.adj[i,y])+2*int(s.adj[j,y])
                                    if m: cl.setdefault((a,m),[]).append(y)
                        yield o,D,i,j,dest,((0,dest),((0,1),) if s.adj[i,j] else (),tuple(tuple(len(cl.get((a,m),())) for m in (1,2,3)) for a in range(3))),cl
def direct(cfg):
    """all quantities of the part, keyed as in the rows"""
    v=Vectors(cfg); f=v.V; adj=v.adj; p=v.p; T=10*p; X=10*np.real(v.F); out=dict(freq=defaultdict(float),pair={},edge={},far=defaultdict(float),rest=defaultdict(float),cellm=defaultdict(float),T=defaultdict(float),diff=defaultdict(float)); rows=defaultdict(lambda:defaultdict(float))
    one=defaultdict(lambda:np.zeros((9,9))); col=defaultdict(lambda:np.zeros(10)); colx=defaultdict(lambda:np.zeros(9)); nb=lambda i,Y:[y for y in Y if adj[i,y]]; S=lambda L:f[:,L].sum(1) if L else np.zeros(30,complex)
    lin=defaultdict(float)
    ones={}
    for o in permutations(range(3)):
        D=[v.ctx[a] for a in o]
        for i in D[0]:
            SB,SC=S(nb(i,D[1])),S(nb(i,D[2])); PB,PC=v.P[o[1]],v.P[o[2]]; UB,UC=PB@f[:,i],PC@f[:,i]; L=[f[:,i],SB,SC,UB,UC,PC@SB,PB@SC,PC@UB,PB@UC]; d=tuple(len(nb(i,Y)) for Y in D[1:]); ones[o,i]=(d,np.array(L)); one[d]+=10/60*v.gram(L)
    out['one']=one
    for o,D,i,j,dest,t,cl in v.pairs():
        m=9 if dest==0 else 10; N=1/(60*m); d,L=ones[o,i]; R=E.rep[t][0]; out['freq'][t]+=N; PX=[v.P[a] for a in o]; fi,fj=f[:,i],f[:,j]
        # the pair itself, in the orientation that has a name
        if t in M.reps:
            W=[v.psi,fi,fj]+[S(cl[q]) for q in cells(t)]+[sum(v.one[y] for y in cl[a,m1])@(fi if s==0 else fj) for s,a,m1 in projections(t)]
            G=10*N*v.gram(W); out['pair'][t]=out['pair'].get(t,0)+G
            for s,k in ((0,i),(1,j)): out['T'][t,s,0]+=N*T[k]; out['T'][t,s,1]+=N*10*(1-9*p[k])
            for q in cells(t): out['cellm'][t,q,0]+=N*sum(T[y] for y in cl[q]); out['cellm'][t,q,1]+=N*sum(10*(1-9*p[y]) for y in cl[q])
            for a in range(3):
                r=[y for y in D[a] if y not in (i,j) and not any(y in z for z in cl.values())]; out['rest'][t,a,0]+=N*sum(T[y] for y in r); out['rest'][t,a,1]+=N*sum(10*(1-9*p[y]) for y in r)
            if dest==0 and not any(m1==3 for _,m1 in cl): out['far'][t,0]+=N*10*(1-9*p[i]-p[j]); out['far'][t,1]+=N*10*(1-9*p[j]-p[i])
        if t[1]:
            w=v.one[j]@fi; out['edge'][t]=out['edge'].get(t,0)+10*N*v.gram([fj,w]); u=fi-w; out['diff'][t]+=10*N*np.real(v.ip(u,u))
        # sums over the partners: contributions of the pairs of one named type
        F6=[v.psi]+list(L[:5]); a=[10*np.real(v.ip(x,fj)) for x in F6]; g6=None
        for x in range(6):
            rows['173',d,dest,x][R]-=a[x]/60
            if dest==0: rows['173',d,0,x][R]+=N*10*np.real(v.ip(F6[x],v.psi)-v.ip(F6[x],fi)); rows['173',d,1,x][R]+=N*10*np.real(v.ip(F6[x],v.psi))
        g6=10*N*v.gram(F6)
        for x in range(6):
            for y in range(6): rows['171',d,x,y][R]+=g6[x,y]*(1 if dest==1 else -1)
        if dest==0:
            for aa,b in ((1,2),(2,1)):
                for u in (False,True): x=L[(2+aa) if u else aa]; rows['188',d,aa,b,u][R]+=10/60*np.real(v.ip(x,PX[b]@fj))-10*N*np.real(v.ip(x,v.psi))
            c=col[d,tuple(min(2,len(cl.get((q,3),()))) for q in (1,2)),tuple(len(nb(j,Y)) for Y in D[1:])]; c+=np.array([10/60*np.real(v.ip(x,fj)) for x in L]+[T[j]/60])
        for q in ((1,2) if dest==0 else (2,)):                                       # triples (i,j,z), z in the cell (q,mask), first the pair (i,j)
            for mask in (1,3):
                for z in cl.get((q,mask),()):
                    k=('267',dest,q,d,mask); w=v.one[z]@fi; val=[1,T[i],T[z],X[i,z],10*np.real(v.ip(w,w))]
                    if mask==3: val+=[X[j,z],10*np.real(v.ip(w,v.one[z]@fj))]
                    for h,y in enumerate(val): rows[k+(h,)][R]-=y/60
        # j in X, X = context B or C of i: grouping by adjacency and number of common neighbours in the third context
        if dest==1:
            for Xc in (1,2):                                                        # the pair has j in D[1]; X = B in this order, X = C in the order with B and C exchanged
                e=d if Xc==1 else d[::-1]; Lx=[L[0],L[1],L[2],L[3],L[4],L[5],L[6],L[8]]   # f_i,S_X,S_Y,P_X f_i,P_Y f_i,P_Y S_X,P_X S_Y,P_X P_Y f_i with X = D[1]
                c=colx[e,Xc,bool(adj[i,j]),len(cl.get((2,3),()))]; c+=np.array([10/60*np.real(v.ip(x,fj)) for x in Lx]+[T[j]/60])
    # triples counted from the pair (i,z)
    for o in permutations(range(3)):
        D=[v.ctx[a] for a in o]
        for i in D[0]:
            d=ones[o,i][0]
            for q in (1,2):
                for z in nb(i,D[q]):
                    y2=[D[0],D[q],D[3-q]]; n=[]
                    for Y in y2:
                        A=[y for y in Y if y not in (i,z)]; n.append((sum(adj[i,y]&~adj[z,y] for y in A),sum(adj[z,y]&~adj[i,y] for y in A),sum(adj[z,y]&adj[i,y] for y in A)))
                    R=E.rep[((0,1),((0,1),),tuple(tuple(map(int,x)) for x in n))][0]; w=v.one[z]@f[:,i]; base=[1,T[i],T[z],X[i,z],10*np.real(v.ip(w,w))]
                    for dest in ((0,1) if q==2 else (0,)):
                        for mask in (1,3):
                            for j in D[dest]:
                                if j==i or bool(adj[j,z])!=(mask==3): continue
                                val=base+([X[j,z],10*np.real(v.ip(w,v.one[z]@f[:,j]))] if mask==3 else [])
                                for h,y in enumerate(val): rows['267',dest,q,d,mask,h][R]+=y/60
    out['rows'],out['col'],out['colx']=rows,col,colx; out['v']=v; return out
# ---------------------------------------------------------------------------------------------- moments
def bitedges(v,o,c):
    """adjacency patterns and index arrays of all tuples of distinct events with contexts o[c[0]], o[c[1]], ..."""
    G=np.meshgrid(*[np.array(v.ctx[o[a]]) for a in c],indexing='ij'); G=[g.ravel() for g in G]; ok=np.ones(len(G[0]),bool)
    for a,b in combinations(range(len(c)),2): ok&=G[a]!=G[b]
    G=[g[ok] for g in G]; pat=np.zeros(len(G[0]),int)
    for k,(a,b) in enumerate(combinations(range(len(c)),2)): pat|=v.adj[G[a],G[b]].astype(int)<<k
    return G,pat
def moments(v):
    cache={}; T=10*v.p; X=10*np.real(v.F)
    def value(c,e,m):
        n=len(c); c=tuple(c)
        if n==0: return 1.
        if c not in cache: cache[c]=[bitedges(v,o,c) for o in permutations(range(3))]
        e={tuple(sorted(x)) for x in e}; want=sum(1<<k for k,x in enumerate(combinations(range(n),2)) if x in e); num=den=0
        for G,pat in cache[c]:
            s=pat==want; den+=len(pat); num+=s.sum() if not m else T[G[m[0]][s]].sum() if len(m)==1 else X[G[m[0]][s],G[m[1]][s]].sum()
        return num/den
    return value
# ---------------------------------------------------------------------------------------------- comparison with the rows
class Table:
    """rows of a line as arrays; partial sums by pair type"""
    def __init__(s,line):
        s.line=line; s.rows=M.rows(*line); I,J,V=[],[],[]
        for k,r in enumerate(s.rows):
            for i,c in r.form.items(): I.append(k); J.append(i); V.append(c)
        s.I,s.J,s.V=np.array(I),np.array(J),np.array(V,float); s.t=TYPE[s.J]
    def parts(s,x):
        """dict row -> {type: partial sum}, and scale"""
        val=s.V*x[s.J]; keep=val!=0; out=defaultdict(lambda:defaultdict(float)); n=len(s.rows)
        k=s.I[keep]*(len(TNAME)+1)+s.t[keep]; u,inv=np.unique(k,return_inverse=True); a=np.bincount(inv,val[keep],len(u)) if len(u) else []
        for q,w in zip(u,a): out[q//(len(TNAME)+1)][TNAME[q%(len(TNAME)+1)]]=w
        return out,np.bincount(s.I,abs(val),n),np.bincount(s.I,val,n)
TNAME=sorted(M.reps); tn={t:k for k,t in enumerate(TNAME)}; TNAME.append(None); TYPE=np.full(max(M.ids.values())+1,len(TNAME)-1)
for q,i in M.ids.items():
    if isinstance(q,tuple) and q and isinstance(q[0],tuple): TYPE[i]=tn[q[0]]
    elif q[0:1]==('energy',): TYPE[i]=tn[E.rep[(0,1),((0,1),),q[1]][0]]
STAT={}
def note(line,k,dev,scale,rows=None):
    s=STAT.setdefault(line,dict(tested=set(),dev=0.,count=0,fail=[])); s['count']+=1
    if scale>TOL: s['tested'].add(k)
    s['dev']=max(s['dev'],dev)
    if dev>1e-8*(1+scale): s['fail'].append((k,dev,scale))
TAB={}
def table(l):
    if l not in TAB: TAB[l]=Table(l)
    return TAB[l]
PAIRROWS={}
def pairrows(l):
    if l not in PAIRROWS:
        by=defaultdict(list)
        for k,r in enumerate(M.rows(*l)): by[r.loc['name'] if 'name' in r.loc else pairtype(r.loc['p']) if 'edge_energies' in l[1] else E.rep[pairtype(r.loc['p'])][0] if 'through' in l[1] else (r.loc['c'],r.loc['edges'],r.loc['counts'])].append((k,r))
        PAIRROWS[l]=by
    return PAIRROWS[l]
def val(form,x): return float(sum(c*x[i] for i,c in form.items()))
def compare(cfg):
    x=M.x(cfg,moments=True); q=direct(cfg); v=q['v']; ev=lambda f:val(f,x)
    present=[t for t in q['pair']]
    # single pairs
    for t in present:
        G=q['pair'][t]; pos={u:k for k,u in enumerate(vectors(t))}
        for k,r in pairrows(('G','model.py:profile:160'))[t]: W=M.value(r,x); note(('G','model.py:profile:160'),k,abs(W-G).max(),abs(G).max())
        for k,r in pairrows(('I','model.py:profile:130'))[t]: note(('I','model.py:profile:130'),k,abs(ev(r.form)-q['freq'][t]),q['freq'][t])
        for s,l in ((0,'model.py:profile:131'),(1,'model.py:profile:132')):
            rr=pairrows(('I',l))[t]; assert len(rr)==2
            for (k,r),w in zip(rr,(q['T'][t,s,0],q['T'][t,s,1])): note(('I',l),k,abs(ev(r.form)-w),abs(w))
        rr=pairrows(('I','model.py:profile:141'))[t]; C=cells(t); assert len(rr)==2*len(C)
        for h,(k,r) in enumerate(rr): w=q['cellm'][t,C[h//2],h%2]; note(('I','model.py:profile:141'),k,abs(ev(r.form)-w),abs(w))
        rr=pairrows(('I','model.py:profile:156'))[t]; assert len(rr)==6
        for h,(k,r) in enumerate(rr): w=q['rest'][t,h//2,h%2]; note(('I','model.py:profile:156'),k,abs(ev(r.form)-w),abs(w))
        rr=pairrows(('I','projections.py:pair_block:112')).get(t,[]); assert len(rr) in (0,2) and (len(rr)==2)==((t,0) in q['far'])
        for h,(k,r) in enumerate(rr): w=q['far'][t,h]; note(('I','projections.py:pair_block:112'),k,abs(ev(r.form)-w),abs(w))
        for k,r in pairrows(('E','model.py:profile:159'))[t]:                       # 10 p_i on the left, the sum over the neighbours in context a on the right
            s,a=r.loc['i'],r.loc['a']; left=G[0,1+s]; plus=sum(c*x[i] for i,c in r.form.items() if c>0); minus=sum(c*x[i] for i,c in r.form.items() if c<0)
            right=sum(G[1+s,pos[u]] for u in pos if u[0]=='S' and u[1]==a)+(G[1,2] if t[1] and t[0][1-s]==a else 0)
            note(('E','model.py:profile:159'),k,max(abs(plus-left),abs(minus+right),abs(left-right)),abs(left))
        for l in ('projections.py:identify:104','projections.py:through_cell:265'):
            for k,r in pairrows(('E',l)).get(t,[]): c=[abs(z*x[i]) for i,z in r.form.items()]; note(('E',l),k,abs(ev(r.form)),max(c))
    for t,G in q['edge'].items():
        for k,r in pairrows(('G','projections.py:edge_energies:274'))[t]: note(('G','projections.py:edge_energies:274'),k,abs(M.value(r,x)-G).max(),abs(G).max())
        for k,r in pairrows(('I','projections.py:edge_energies:275'))[t]: note(('I','projections.py:edge_energies:275'),k,abs(ev(r.form)-q['diff'][t]),abs(q['diff'][t]))
    # sums over partners, type by type
    for l,key in (('projections.py:grouped:171',lambda r:('171',r.loc['d'],r.loc['i'],r.loc['j'])),('projections.py:grouped:173',lambda r:('173',r.loc['d'],r.loc['dest'],r.loc['i'])),('projections.py:sum_projections:188',lambda r:('188',r.loc['d'],r.loc['a'],r.loc['b'],r.loc['use_projection']))):
        tab=table(('E',l)); parts,scale,total_=tab.parts(x)
        for k,r in enumerate(tab.rows):
            if scale[k]<TOL: continue
            w=q['rows'].get(key(r),{}); g=parts.get(k,{}); dev=max([abs(w.get(t,0)-g.get(t,0)) for t in set(w)|set(g)]+[abs(total_[k])]); note(('E',l),k,dev,scale[k])
    tab=table(('E','projections.py:through_cell:267')); parts,scale,total_=tab.parts(x)
    for k,r in enumerate(tab.rows):
        if scale[k]<TOL: continue
        key='267',r.loc['dest'],r.loc['a'],r.loc['d'],r.loc['mask']; g=parts.get(k,{}); h=component(r); w=q['rows'].get(key+(h,),{}); dev=max([abs(w.get(t,0)-g.get(t,0)) for t in set(w)|set(g)]+[abs(total_[k])]); note(('E',tab.line[1]),k,dev,scale[k])
    # Gram blocks of a first root of class d
    l=('G','projections.py:grouped:177')
    for k,r in enumerate(M.rows(*l) if l not in TAB else TAB[l]):
        TAB.setdefault(l,[]);
        if len(TAB[l])<88 and r not in TAB[l]: TAB[l].append(r)
        d,dest=r.loc['d'],r.loc['dest']
        if d not in q['one']: continue
        lab=labels177(k,r); g=defaultdict(lambda:np.zeros(6))
        for o,D,i,j,ds,t,cl in q['list']:
            if ds==dest and degree(t,0)==d: z=q['F'][o,i,j]; g[t[1],common(t),degree(t,1)]+=np.append(z[:5],10*v.p[j])/60
        W=np.zeros((5+len(lab),)*2); W[:5,:5]=q['one'][d][:5,:5]
        for y,c in enumerate(lab): W[:5,5+y]=W[5+y,:5]=g[c][:5]; W[5+y,5+y]=g[c][5]
        assert set(g)<=set(lab); note(l,k,abs(M.value(r,x)-W).max(),abs(W).max())
    twice_num(q,x)
    moment_num(q,x,cfg)
COMP={}
def component(r):
    """which of the seven quantities the row counts (exact comparison with triple_rows)"""
    if r.index not in COMP:
        f=norm(E.reduce(r.form)); COMP[r.index]=[norm(E.reduce(z)) for z in triple_rows(r.loc['dest'],r.loc['a'],r.loc['d'],r.loc['mask'])].index(f)
    return COMP[r.index]
LAB={}
def match(form,n,cols):
    """order of the columns of a stored block: the group of every column, by exact comparison of the forms"""
    f=lambda z:tuple(sorted(E.reduce(z).items())); m=len(form)-n; mine=defaultdict(list)
    for name,c in cols.items(): mine[tuple(f(z) for z in c)].append(name)
    return [mine[tuple(f(form[a][n+y]) for a in range(n))+(f(form[n+y][n+y]),)].pop() for y in range(m)]
def labels177(k,r):
    if k not in LAB:
        d,dest=r.loc['d'],r.loc['dest']; col=defaultdict(lambda:[{} for _ in range(6)])
        for t in BYROOT[dest,d]:
            c=col[t[1],common(t),degree(t,1)]
            for a in range(1,6): add(c[a-1],column(t,a),9 if dest==0 else 10)
            add(c[5],E.ip(t,F1,F1),9 if dest==0 else 10)
        LAB[k]=match(r.form,5,col)
    return LAB[k]
def twice_num(q,x):
    l=('G','twice_split:arrow:29')
    if l not in TAB:
        R=M.rows(*l); by=defaultdict(list); TAB[l]=[]
        for k,r in sorted(enumerate(R),key=lambda z:z[1].index): by[r.loc['d']].append((k,r))
        for d,Q in by.items():
            col=defaultdict(lambda:[{} for _ in range(10)])
            for t in BYROOT[0,d]:
                c=col[tuple(min(2,z) for z in common(t)[1:]),degree(t,1)]; L=[[F0],neighbours(t,1),neighbours(t,2),proj(t,0,1),proj(t,0,2)]
                for a in range(5): inner(t,L[a],[F1],c[a],9)
                for a,w,Y in ((5,1,2),(6,2,1),(7,3,2),(8,4,1)): inner(t,L[w],proj(t,1,Y),c[a],9)
                add(c[9],E.ip(t,F1,F1),9)
            f=Q[0][1].form; B0=common_block(d,0); cols=dict(col); cols['i']=[f[a][0] for a in range(9)]+[f[0][0]]; TAB[l].append((Q[0],d,0,match(f,9,cols)))
            for (k,r),X in zip(Q[1:],(1,2)):
                col=defaultdict(lambda:[{} for _ in range(9)])
                for t in BYROOT[1,d if X==1 else d[::-1]]:
                    c=col[bool(t[1]),common(t)[2]]; SX,SY,PY=neighbours(t,1),neighbours(t,2),proj(t,0,2)
                    for a,z in enumerate((([F0],[F1]),(SX,[F1]),(SY,[F1]),([F0],[F1]),(PY,[F1]),(SX,proj(t,1,2)),(SY,[F1]),(PY,[F1]),([F1],[F1]))): inner(t,z[0],z[1],c[a],10)
                TAB[l].append(((k,r),d,X,match(r.form,8,col)))
    for (k,r),d,X,lab in TAB[l]:
        if d not in q['one']: continue
        one=q['one'][d]
        if d[0]==d[1] or X==0: pass
        if X==0:
            g={(a,b):c for (e,a,b),c in q['col'].items() if e==d}; W=np.zeros((9+len(lab),)*2); W[:9,:9]=one
            for y,c in enumerate(lab):
                z=np.append(one[:,0],one[0,0]) if c=='i' else g.get(c,np.zeros(10)); W[:9,9+y]=W[9+y,:9]=z[:9]; W[9+y,9+y]=z[9]
            assert set(g)<=set(lab)
        else:
            Y=3-X; I=[0,X,Y,X+2,Y+2,X+4,Y+4,Y+6]; g={(a,b):c for (e,h,a,b),c in q['colx'].items() if e==d and h==X}; W=np.zeros((8+len(lab),)*2); W[:8,:8]=one[np.ix_(I,I)]
            for y,c in enumerate(lab): z=g.get(c,np.zeros(9)); W[:8,8+y]=W[8+y,:8]=z[:8]; W[8+y,8+y]=z[8]
            assert set(g)<=set(lab)
        note(l,k,abs(M.value(r,x)-W).max(),abs(W).max())
def moment_num(q,x,cfg):
    v=q['v']; mom=moments(v); T=10*v.p; X=10*np.real(v.F); ev=lambda f:val(f,x)
    for l in ('model.py:exchange:107','model.py:exchange:109','model.py:exchange:116'):
        for k,r in enumerate(M.rows('E',l)):
            c,e,a=r.loc['c'],r.loc['edges'],r.loc['a']; m=() if l.endswith('109') else r.loc['m'] if l.endswith('107') else (r.loc['i'],); left=mom(c,e,m)*(10 if l.endswith('109') else 1); key=mkey(c,e,m); f=dict(r.form)
            # the average on the left against the value of the rest of the row, up to the factor of the stored equation
            c0=f.pop(key); note(('E',l),k,max(abs(ev(f)/c0*(10 if l.endswith('109') else 1)+left),abs(x[key]-mom(c,e,m))),abs(left))
    for k,r in enumerate(M.rows('I','model.py:exchange:91')): w=mom(r.loc['c'],r.loc['edges'],()); note(('I','model.py:exchange:91'),k,abs(ev(r.form)-w),w)
    for k,r in enumerate(M.rows('I','model.py:exchange:93')):
        c,e=r.loc['c'],r.loc['edges']; ok=[]
        for i in range(len(c)): ok+=[(abs(ev(r.form)-w),abs(w)) for w,f in ((mom(c,e,(i,)),{mkey(c,e,(i,)):1}),(10*mom(c,e,())-9*mom(c,e,(i,)),{mkey(c,e,()):10,mkey(c,e,(i,)):-9})) if f==r.form]
        note(('I','model.py:exchange:93'),k,*(min(ok) if ok else (9.,9.)))      # no such form: an error
    for k,r in enumerate(M.rows('I','model.py:exchange:96')):
        c,e,i,j=r.loc['c'],r.loc['edges'],r.loc['i'],r.loc['j']; s=1 if any(z<0 for z in r.form.values()) else -1                # 10 |f_i - s f_j|^2
        w=mom(c,e,(i,))+mom(c,e,(j,))-2*s*mom(c,e,(i,j)); note(('I','model.py:exchange:96'),k,abs(ev(r.form)-w),abs(w))
    # link: average over the pairs of the product of cell sizes and marks, against both halves of the row
    tab=table(('E','model.py:link:191')); parts,scale,total_=tab.parts(x); Q=q['list']
    for k,r in enumerate(tab.rows):
        c,e,m,terms=r.loc['c'],r.loc['edges'],r.loc['m'],r.loc['terms']; d,ee=r.loc['d'],r.loc['e']; cell=[(d[h],sum(1<<s for s in (0,1) if (s,h) in ee)) for h in range(2,len(d))]; tot=0; by=defaultdict(float)
        for o,D,i,j,dest,t,cl in Q:
            if t[0]!=c or t[1]!=e: continue
            w=1/(60*(9 if dest==0 else 10))
            for z in terms: w*=len(cl.get(z,()))
            if not w: continue
            L=[[i],[j]]+[cl.get(z,[]) for z in cell]
            if len(m)==0: s=1
            elif len(m)==1: s=sum(T[y] for y in L[m[0]])
            else: s=sum(X[y,z] for y in L[m[0]] for z in L[m[1]])
            tot+=w*s; by[E.rep[t][0]]+=w*s
        g=parts.get(k,{}); dev=max([abs(-g.get(t,0)-by.get(t,0)) for t in (set(g)|set(by))-{None}]+[abs(g.get(None,0)-tot),abs(total_[k])]); note(('E','model.py:link:191'),k,dev,scale[k])
def run(out,seconds,sources):
    cfgs=[]
    for s in sources:
        if s.endswith('.pkl'): cfgs+=[('%s %d'%(os.path.basename(s)[:-4],k),k,a) for k,a in pickle.load(open(s,'rb')).items()]
        else:
            f,z=s.split(':'); lo,hi=map(int,z.split('-')); cfgs+=[('%s:%d'%(f,k),k,None if f=='graphs.txt' else None) for k in range(lo,hi)]
    used=[]
    for name,k,a in cfgs:
        if time.time()-T0>seconds: break
        try: cfg=config(k,a=a) if a is not None else config(k,file=name.split(':')[0])
        except AssertionError: continue
        q0=time.time(); compare_all(cfg); used.append((name,int(min(cfg.adj[i,cfg.ctx[c]].sum() for i in range(30) for c in range(3) if c!=i//10)))); print(name,'smallest degree',used[-1][1],'%.1fs'%(time.time()-q0),'failures',sum(len(s['fail']) for s in STAT.values()),'%.0fs'%(time.time()-T0),flush=True)
        pickle.dump((used,STAT),open(out,'wb'))
def compare_all(cfg):
    global direct
    q=ORIG(cfg); v=q['v']; q['list']=list(v.pairs()); q['F']={}
    for o in permutations(range(3)):
        for i in v.ctx[o[0]]:
            nb=lambda Y:[y for y in Y if v.adj[i,y]]; D=[v.ctx[a] for a in o]; S=lambda L:v.V[:,L].sum(1) if L else np.zeros(30,complex); L=np.array([v.V[:,i],S(nb(D[1])),S(nb(D[2])),v.P[o[1]]@v.V[:,i],v.P[o[2]]@v.V[:,i]]); G=10*np.real(L.conj()@(v.J[:,None]*v.V))
            for j in D[0]+D[1]:
                if j!=i: q['F'][o,i,j]=G[:,j]
    direct=lambda c:q; compare(cfg)
ORIG=direct
def summary(files):
    used=[]; S={}
    for f in files:
        u,s=pickle.load(open(f,'rb')); used+=u
        for l,w in s.items():
            z=S.setdefault(l,dict(tested=set(),dev=0.,count=0,fail=[])); z['tested']|=w['tested']; z['dev']=max(z['dev'],w['dev']); z['count']+=w['count']; z['fail']+=w['fail']
    print('configurations',len(used),'different',len({u for u,_ in used}),'with a leaf',sum(m==1 for _,m in used),'stored',sum('txt' in u for u,_ in used))
    for l in sorted(S): print('%-36s rows %6d  nonzero in some configuration %6d  comparisons %8d  largest deviation %.1e  failures %d'%(l[0]+' '+l[1],LINES[l],len(S[l]['tested']),S[l]['count'],S[l]['dev'],len(S[l]['fail'])))
    return S
if __name__=='__main__':
    if sys.argv[1]=='summary': summary(sys.argv[2:])
    else: run(sys.argv[1],float(sys.argv[2]),sys.argv[3:])
