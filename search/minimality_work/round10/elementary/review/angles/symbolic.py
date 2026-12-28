"""Complete symbolic check of all rows of part "angles".
Every row is rebuilt here from the statement of the condition: averages of products of root and pair quantities are written in the variables with the
names defined in evalmodel.py. Then the set of rebuilt rows is compared with the set of stored rows, for ALL degree classes and ALL pair types of the model
(so also for the shapes that random graphs do not meet). Only the names of the variables are taken from the model (M.ids, M.reps)."""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review/angles')
from bench import *
from witness import cap10,cls
from itertools import product
M=Model(); IDS=M.ids; ONE=('moment',(),(),())
rev=lambda d:tuple(d)[::-1]
class L(dict):
    """linear form in named variables"""
    def __add__(s,o):
        r=L(s)
        for k,v in o.items(): r[k]=r.get(k,0)+v
        return L({k:v for k,v in r.items() if v})
    def __sub__(s,o): return s+(-1)*o
    def __rmul__(s,c): return L({k:c*v for k,v in s.items() if c*v})
    def __neg__(s): return (-1)*s
    __mul__=__rmul__
def V(*name): assert name in IDS,name; return L({name:1})
S=lambda it:sum(it,L())
# --- pair types: (dest,edge,d,e,m); i in A has degrees d=(to B, to C); j has degrees e in the two other contexts ((B,C) for dest 0, (A,C) for dest 1); m common neighbours
def key(t):
    dest,edge,d,e,m=t
    if dest==0: return ((0,0),(),((0,0,0),)+tuple((d[a]-m[a],e[a]-m[a],m[a]) for a in (0,1)))
    if edge: return ((0,1),((0,1),),((0,e[0]-1,0),(d[0]-1,0,0),(d[1],e[1],0)))
    return ((0,1),(),((0,e[0],0),(d[0],0,0),(d[1]-m[0],e[1]-m[0],m[0])))
def typ(k):
    c,edge,n=k; dest=c[1]
    if dest==0: return (0,False,(n[1][0]+n[1][2],n[2][0]+n[2][2]),(n[1][1]+n[1][2],n[2][1]+n[2][2]),(n[1][2],n[2][2]))
    b=int(bool(edge)); return (1,bool(edge),(n[1][0]+b,n[2][0]+n[2][2]),(n[0][1]+b,n[2][1]+n[2][2]),(n[2][2],))
def act(t,swap,exch):
    dest,edge,d,e,m=t
    if swap: d,e=e,d
    if exch: assert dest==0; d,e,m=rev(d),rev(e),rev(m)
    return (dest,edge,d,e,m)
MOVES={0:[(0,0),(1,0),(0,1),(1,1)],1:[(0,0),(1,0)]}
TYPES={}                 # type -> (type of the representative, swap, exch) with act(rep,swap,exch)=type
for q in M.reps:
    t=typ(q); assert key(t)==q
    for g in MOVES[t[0]]:
        u=act(t,*g); assert u not in TYPES or TYPES[u][0]==t; TYPES.setdefault(u,(t,)+g)
REPS={typ(q) for q in M.reps}
print('pair types up to renaming',len(REPS),'all',len(TYPES))
# --- averages of pair quantities over a type, in terms of the representative.  Under an automorphism of the representative the names are identified (the averages are equal).
def cells(k): return [(a,s) for a in range(3) for s in (1,2,3) if k[2][a][s-1]]
def raw(t,what,*arg):
    """names of the averages for the type t; what: r; t (arg 0: 10p_i, 1: 10p_j); cross (arg X=0,1: 10 Re<f_j|P_X|f_i>, X the first or second context that is allowed);
    norm (arg root s, X): 10|P_T f_s|^2 with T the common neighbours in X; mass (X): 10|sum over T of f_y|^2; mix (s,X): 10 Re<f_s|sum over T>"""
    rep,swap,exch=TYPES[t]; k=key(rep); ctx=lambda X:(1+(X^exch)) if t[0]==0 else 2
    if what=='r': return V(k,'r')
    if what=='t': return V(k,arg[0]^swap)
    if what=='cross': return V(k,'cross',ctx(arg[0]))
    if what=='x': return V(k,'x')
    s=arg[0]^swap; h=3+cells(k).index((ctx(arg[-1]),3))
    if what=='norm': return V(k,'norm',s,h)
    if what=='mass': return V(k,h,h)
    if what=='mix': return V(k,h,s+1)
AUT={}
for t in REPS: AUT[key(t)]=[(sw,ex) for sw,ex in MOVES[t[0]] if act(t,sw,ex)==t and (sw,ex)!=(0,0)]
def canon(form):
    """identify the names of the variables r,0,1,x,cross,norm,mass of a representative that are equal by an automorphism of the pair type"""
    out=L()
    for n,c in form.items():
        if isinstance(n[0],tuple) and AUT[n[0]]:
            k=n[0]; ce=cells(k); names=[n]
            for sw,ex in AUT[k]:
                def cell(h): a,s=ce[h-3]; a2=(0,2,1)[a] if ex else ((1,0,2)[a] if sw and k[0][1] else a); s2=3-s if sw and s!=3 else s; return 3+ce.index((a2,s2))
                if n[1] in('r','x'): m=n
                elif len(n)==2: m=(k,n[1]^sw)
                elif n[1]=='cross': m=(k,'cross',(0,2,1)[n[2]] if ex else n[2])
                elif n[1]=='norm': m=(k,'norm',n[2]^sw,cell(n[3]))
                elif len(n)==3 and isinstance(n[1],int):
                    a,b=n[1],n[2]; f=lambda h:h if h==0 else 1+((h-1)^sw) if h<3 else cell(h); a,b=f(a),f(b); m=(k,max(a,b),min(a,b))
                else: raise KeyError(n)
                assert m in IDS,(n,m); names.append(m)
            n=min(names,key=str)
        out=out+L({n:c})
    return out
# --- root averages: sums over the types with a fixed degree of i
D0=sorted({t[2] for t in TYPES}); NON=[[t for t in TYPES if t[0]==dest and not t[1]] for dest in (0,1)]; EDGE=[t for t in TYPES if t[1]]
byd=[{d:[t for t in NON[k] if t[2]==d] for d in D0} for k in (0,1)]; ebd={d:[t for t in EDGE if t[2]==d] for d in D0}
print('degree classes',len(D0),'non-adjacent types',[len(x) for x in NON],'edge types',len(EDGE))
r={d:S(raw(t,'r') for t in byd[0][d]) for d in D0}                      # E[1_d]:   weight 1/540 per pair, nine partners: the frequencies sum to E[1_d]
t_={d:S(raw(t,'t',0) for t in byd[0][d]) for d in D0}                   # E[1_d t_i]
so=lambda a,b:tuple(sorted((a,b)))
q={d:S(10*V('d19','square',so(t[2],t[3])) for t in ebd[d]) for d in D0}               # E[1_d qB]: ten partners in B, weight 1/600
y={d:S(20*V('d19','half_product',so(t[2],t[3])) for t in ebd[d]) for d in D0}         # E[1_d t_i mB]
en=lambda t:V('energy',key(t)[2])
w={d:S(10*en(t) for t in ebd[d]) for d in D0}                                         # E[1_d t_i qB]
mm={d:S(10*raw(t,'t',1) for t in ebd[d]) for d in D0}                                 # E[1_d mB]
lo=lambda d:min(d,rev(d)); H={d:2*V('d19','half_second',lo(d)) for d in D0}           # E[1_d t_i^2]
diag={d:V('four','diag',d) for d in D0}; dmix={d:V('four','diag_mix',lo(d)) for d in D0}
def lab(t):
    """name of the orbit of a non-adjacent type and the indices of its norms for the first and second context (definition in evalmodel.py)"""
    dest,_,d,e,m=t; a=(so(d,e),m)
    if dest: return (1,a),0,None
    b=(so(rev(d),rev(e)),rev(m)); 
    if a==b: return (0,a),0,0
    return ((0,a),0,1) if a<b else ((0,b),1,0)
prod=lambda t:2*V('four','product',lab(t)[0])                                          # E[1_type t_i t_j]
def nrm(t,X):                                                                           # E[1_type |<g_j|P_X|g_i>|^2]
    k,i1,i2=lab(t); return V('four','norm',k,(i1,i2)[X]) if t[4][X] else L()
mix=lambda t:V('four','mix',lab(t)[0]) if t[0]==0 and t[4][0] and t[4][1] else L()     # E[1_type Re conj(<g_j|P_B|g_i>)<g_j|P_C|g_i>]
K={d:diag[d]+S(9*nrm(t,0) for t in byd[0][d]) for d in D0}                              # E[1_d |P_A P_B g_i|^2]
U={d:dmix[d]+S(9*mix(t) for t in byd[0][d]) for d in D0}                                # E[1_d Re<P_A P_B g_i|P_A P_C g_i>]
Vf={d:S(10*nrm(t,0) for t in byd[1][rev(d)]) for d in D0}                               # E[1_{rev d} |P_B P_C g_i|^2]=E[1_d |P_C P_B g_i|^2]
C={d:V('four','C',d) for d in D0}; X={d:V('four','X',lo(d)) for d in D0}
Q,Dv,Cv=[32*V('four','sum',z) for z in 'QDC']; Fi=32*V('four','fifth'); one=V(*ONE)
tw=lambda d,a,b:V('twice',d,(a,b))
Z=L(); exp={}                                                                            # expected rows by line: list of forms or matrices
def put(line,f): exp.setdefault(line,[]).append(f)
def sym(rows): 
    n=len(rows); return [[rows[max(i,j)][min(i,j)] for j in range(n)] for i in range(n)]
# ---- coupled.py
for d in D0:
    put('E115',10*t_[d]-H[d]-S(9*prod(t) for t in byd[0][d])); put('E115',10*t_[d]-y[d]-S(10*prod(t) for t in byd[1][d]))
put('E117',Q-S(60*q[d] for d in D0)); put('E117',8*Dv-S(480*K[d] for d in D0)+4*Q-3*one); put('E117',Cv-S(60*U[d] for d in D0)); put('E117',Cv-S(60*Vf[d] for d in D0))
for d in D0:
    e=rev(d); put('E133' if d<=e else 'E135',Vf[d]-C[d])
    if d>e: continue
    put('G57',sym([[r[d]],[t_[d],H[d]],[q[d],w[d],diag[d]],[q[e],w[e],dmix[d],diag[e]]]))
    for f in (dmix[d],q[d]-diag[d]-dmix[d],q[e]-diag[e]-dmix[d]): put('I65',f)
    put('G143',sym([[q[d]-K[d]],[-U[d],q[e]-K[e]]]))
    G=sym([[r[d]],[q[d],q[d]],[q[e],Z,q[e]]]); F=sym([[r[d]+q[d]+q[e]],[2*q[d],q[d]+K[d]+Vf[d]],[2*q[e],U[d],q[e]+K[e]+Vf[e]]])     # K[e]=E[1_d|P_A P_C g|^2], Vf[e]=E[1_d|P_B P_C g|^2]
    put('G145',[[420*G[i][j]+18*t_[d]-200*F[i][j] for j in range(3)] for i in range(3)])          # 200((21/10)(G - p) + 3p - F), p=t/10
seen=set()
for t in TYPES:
    if t[1]: continue
    (a,b),(c,h)=cap10(t[2]),cap10(t[3]); f,ti,tj,pr=raw(t,'r'),raw(t,'t',0),raw(t,'t',1),prod(t); dest,_,d,e,m=t
    I=[a*c*f-a*h*tj-b*c*ti+b*h*pr,a*tj-b*pr,c*ti-h*pr]
    ent=[[pr]]
    for X_ in range(len(m)): ent.append([raw(t,'cross',X_) if m[X_] else Z]+[mix(t) if X_ else None][:X_]+[nrm(t,X_)])
    idx=[0]+[1+X_ for X_ in range(len(m)) if m[X_]]; B=sym(ent); B=[[B[i][j] for j in idx] for i in idx]
    # the model keeps one member of every orbit: offer all of them
    put('orbit',(lab(t)[0],I,B,[f-4*nrm(t,X_) if m[X_] else None for X_ in range(len(m))]))
put('IQ',81*one-4*Q)
# ---- pencil.py
put('E102',Cv-S(60*C[d] for d in D0)); put('E102',Fi-S(30*X[d] for d in D0))          # fifth is defined as half of the sum of Re<P_C P_B g|P_B P_C g>
for d in D0:
    e=rev(d)
    if d>e: continue
    a,b=cap10(d); wh=tw(d,3,3); wk=tw(d,3,3) if d==e else tw(d,4,4); wx=tw(d,7,8)
    def B(r,t,U,V_,h,k,x): return sym([[U],[Z,V_],[Z,Z,r-U-V_],[h,Z,-h,h],[Z,k,-k,x,k],[t,t,-t,t,t,10*t]])
    M1=B(r[d],t_[d],q[d],q[e],C[d],C[e],X[d]); W1=B(t_[d],H[d],w[d],w[e],wh,wk,wx)
    put('G90',[[a*M1[i][j]-b*W1[i][j] for j in range(6)] for i in range(6)]); put('G91',W1)
    for j,c,v in [(d,C[d],wh)]+([(e,C[e],wk)] if e!=d else []): put('G94',sym([[b*c],[b*v,a*v],[b*t_[d],b*H[d],10*b*t_[d]-b*y[rev(j)]]]))
# ---- fastcancel.py
CL=sorted({cls(d) for d in D0}); tyc={}
for t in byd[0].values():
    for u in t:
        if u[4][0]: tyc.setdefault((cls(u[2]),cls(u[3])),[]).append(u)
pres={(t[3],cls(t[2])) for t in EDGE}           # centre degree (towards the ends first), class of the end
for a in CL:
    for b in CL:
        if b<a: continue
        T=tyc.get((a,b),[]); two=[u for u in T if u[4][0]>1]
        if not two: continue
        zz=S(V('four','intra',d,a,b) for d in D0 if (d,a) in pres and (d,b) in pres)                                    # sum over centres of (sum of squares over class a)(sum over class b)
        if a==b: zz=zz-S(10*V('four','edge4',so(t[2],t[3])) for t in EDGE if cls(t[2])==a)                              # minus the coincident ends
        yy=S(9*nrm(u,0) for u in T)
        for k in (1,-1):
            g=S(raw(u,'norm',0,0)+raw(u,'norm',1,0)+2*k*raw(u,'cross',0) for u in two)                                # 10|P_T(f_i + k f_j)|^2, average over pairs (1/540)
            put('I55',81*g-20*(zz-yy))
# ---- adjacent_mass.py
mass2={d:64*V('four','mass2',d) for d in D0}; massm={d:64*V('four','mass_mix',lo(d)) for d in D0}; mq=lambda d,s:8*V('four','qm',d,s)
put('E38',S(9*t[4][0]*prod(t) for t in NON[0])+S(d[0]*H[d]-mass2[d] for d in D0)); put('E38',S(10*t[4][0]*prod(t) for t in NON[1])-S(massm[d] for d in D0))
for d in D0:
    e=rev(d); k=d[0]
    if d<=e:
        a,b,c,f=mq(d,1),mq(d,0),mq(e,0),mq(e,1)          # E[1_d mB qB], E[1_d mC qB], E[1_d mB qC], E[1_d mC qC]
        put('G61',sym([[r[d]],[t_[d],H[d]],[mm[d],y[d],mass2[d]],[mm[e],y[e],massm[d],mass2[e]],[q[d],w[d],a,b,diag[d]],[q[e],w[e],c,f,dmix[d],diag[e]]]))
        put('I62',a-t_[d]); put('I62',f-t_[d]); put('I62',10*(r[d]-q[d]-q[e])-mm[d]-mm[e]+a+b+c+f-t_[d])
        h,l=d; put('I78',100*h*l*r[d]-90*h*mm[e]-90*l*mm[d]+81*massm[d]); put('I78',90*l*mm[d]+90*(h-1)*mm[e]-100*(h-1)*l*r[d]-81*massm[d])
    put('I72',90*(2*k-1)*mm[d]-81*mass2[d]-100*k*(k-1)*r[d])
    a,c=mq(d,1),mq(e,0)                                   # E[1_d mB qB], E[1_d mB qC]
    for R,T in ((q[d],a),(q[e],c),(r[d]-q[d]-q[e],mm[d]-a-c)): put('I76',10*k*R-9*T); put('I76',9*T-10*(k-1)*R)
# ---- comparison
def norm(form,G):
    f=lambda x:tuple(sorted(((str(k),v) for k,v in canon(x).items()))); return tuple(tuple(f(x) for x in row) for row in form) if G else f(form)
def stored(kind,line): 
    out=[]
    for q_ in M.rows(kind,line):
        nm=lambda g:L({k if k!=1 else ONE:c for k,c in M.names(g).items()}); out.append([[nm(x) for x in row] for row in q_.form] if kind=='G' else nm(q_.form))
    return out
def compare(tag,kind,line,scaled=True):
    A=Counter(norm(f,kind=='G') for f in stored(kind,line)); B=Counter(norm(f,kind=='G') for f in exp[tag]); ok=A==B
    print('%-8s %s %-28s stored %5d rebuilt %5d'%(tag,kind,line,sum(A.values()),sum(B.values())),'IDENTICAL' if ok else 'DIFFERENT: only stored %d, only rebuilt %d'%(sum((A-B).values()),sum((B-A).values()))); return ok
if __name__=='__main__':
    good=[compare('E115','E','coupled.py:apply:115'),compare('E117','E','coupled.py:apply:117'),compare('E133','E','coupled.py:apply:133'),compare('E135','E','coupled.py:apply:135'),
     compare('G57','G','coupled.py:apply:57'),compare('G143','G','coupled.py:apply:143'),compare('G145','G','coupled.py:apply:145'),compare('I65','I','coupled.py:apply:65'),compare('IQ','I','coupled.py:Q:159'),
     compare('E102','E','pencil.py:apply:102'),compare('G90','G','pencil.py:apply:90'),compare('G91','G','pencil.py:apply:91'),compare('G94','G','pencil.py:apply:94'),compare('I55','I','fastcancel.py:apply:55'),
     compare('E38','E','adjacent_mass.py:apply:38'),compare('G61','G','adjacent_mass.py:apply:61'),compare('I62','I','adjacent_mass.py:apply:62'),compare('I72','I','adjacent_mass.py:apply:72'),compare('I76','I','adjacent_mass.py:apply:76'),compare('I78','I','adjacent_mass.py:apply:78')]
    # pair rows: every stored row must be the row of some member of the orbit
    pool={k:set() for k in ('96','108','110','112','114')}; orbits=set()
    for o,I,B,N in exp['orbit']:
        orbits.add(o)
        for f in I: pool['96'].add(norm(f,False))
        if len(B)>1: pool['108'].add(norm(B,True))
        else: pool['110'].add(norm(B[0][0],False))
        for X_,f in enumerate(N):
            if f is not None: pool['112' if X_==0 else '114'].add(norm(f,False))
    for n,kind in (('96','I'),('108','G'),('110','I'),('112','I'),('114','I')):
        A=[norm(f,kind=='G') for f in stored(kind,'coupled.py:apply:'+n)]; miss=[f for f in A if f not in pool[n]]; good.append(not miss)
        print('%-8s %s %-28s stored %5d, different %5d, orbits %d:'%(n,kind,'coupled.py:apply:'+n,len(A),len(set(A)),len(orbits)),'ALL are rows of a member of the orbit' if not miss else '%d ROWS NOT EXPLAINED'%len(miss))
    print('coupled.py:apply:132: nonzero coefficients',sum(len(f) for f in stored('E','coupled.py:apply:132')))
    print('ALL ROWS EXPLAINED' if all(good) else 'SOME ROW NOT EXPLAINED')
