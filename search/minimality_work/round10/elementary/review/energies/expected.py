"""Every stored row of the part is compared, coefficient by coefficient, with the form written down from the statements in REPORT.md.
The expected forms are built here from the names of the variables only (their meaning: control/evalmodel.py). No model code is called.
Notation. tau=(colours,edges,counts) type of an ordered pair (i,j); d=(deg_Y(i),deg_Z(i)), h or e the degrees of j. S exchanges i and j, X exchanges the two other contexts.
[..] average over the six orders, i in the first context, j in the first (540 terms) or in the second one (600 terms), E_d: average over the 60 pairs (order,i) with the degree d."""
from lines import *; import bench as _bench; Model=_bench.Model; from fractions import Fraction as Q
M=Model(); ids=M.ids; one={0:1}
def lin(*terms):
    """integer combination of forms, zeros removed"""
    r=Counter()
    for c,f in terms:
        for i,v in f.items(): r[i]+=c*v
    return {i:v for i,v in r.items() if v}
def var(*name): return {ids[name]:1}
def add(fs): return lin(*((1,f) for f in fs))
# ---- types, symmetries, representatives
sw=lambda z:(z[1],z[0],z[2])
def S(t): c,e,n=t; return (c,e,tuple(map(sw,n))) if c[1]==0 else (c,e,(sw(n[1]),sw(n[0]),sw(n[2])))
def X(t): c,e,n=t; return (c,e,(n[0],n[2],n[1]))
def degrees(t):
    c,e,n=t
    if c[1]==0: return tuple((n[1][k]+n[1][2],n[2][k]+n[2][2]) for k in (0,1))
    k=len(e); return ((n[1][0]+n[1][2]+k,n[2][0]+n[2][2]),(n[0][1]+n[0][2]+k,n[2][1]+n[2][2]))
FULL={}                                   # type -> (representative, exchanged roots?, exchanged contexts?)
for r in M.reps:
    for s in (0,1):
        for x in ((0,1) if r[0][1]==0 else (0,)):
            t=S(r) if s else r; t=X(t) if x else t
            FULL.setdefault(t,(r,s,x))
def R(t): return var(FULL[t][0],'r')
def T(t,k): r,s,_=FULL[t]; return var(r,k^s)            # [t_i], [t_j]
def REI(t): return var(FULL[t][0],'x')                  # [10 Re <f_i|f_j>] on edges
def index(r,s,a,m):
    """position of P_{cell} f_s in the vector list of the type r: psi, f_i, f_j, cell sums, projections"""
    c,e,n=r; cells=[(b,k+1) for b in range(3) for k in range(3) if n[b][k]]; v=3+len(cells)
    for b,k in cells:
        if b in c: continue
        for q in (0,1):
            if k>>q&1:
                if (q,b,k)==(s,a,m): return v
                v+=1
    return None
def path(t,a):
    """[10 Re <P_a f_i | P_b f_j>], {a,b}={1,2}: only the cell of neighbours of i alone in a and the cell of neighbours of j alone in b contribute"""
    r,s,x=FULL[t]; a1=a^(3*x); b1=3-a1           # contexts in the representative
    if s: a1,b1=b1,a1                            # roots exchanged: first root of r is j; <P_a f_i|P_b f_j> = <P_b f_(first)|P_a f_(second)>
    u,v=index(r,0,a1,1),index(r,1,b1,2)
    return {} if u is None or v is None else var(r,'entry',max(u,v),min(u,v))
def cross(t,a):
    """[10 Re <f_j | P_a f_i>]"""
    r,s,x=FULL[t]; a1=a^(3*x); return var(r,'cross',a1) if r[2][a1][2] else {}
SAME=[t for t in FULL if t[0][1]==0]; EDGE=[t for t in FULL if t[0][1]==1 and t[1]]
EC={degrees(t):t for t in EDGE}; assert len(EC)==len(EDGE)
CLS=sorted({degrees(t)[0] for t in SAME}); assert CLS==sorted({d for d,h in EC}); rev=lambda d:d[::-1]
# ---- averages over the roots of a degree class
srt=lambda *a:tuple(sorted(a))
sq=lambda d,h:var('d19','square',srt(d,h)); hp=lambda d,h:var('d19','half_product',srt(d,h)); en=lambda d,h:var('energy',EC[d,h][2])       # [|G|^2], [t_i t_j]/2, [t_i|G|^2]
part=defaultdict(list) if 'defaultdict' in globals() else None
from collections import defaultdict
part=defaultdict(list)
for d,h in sorted(EC): part[d].append(h)
same=defaultdict(list)
for t in SAME: same[degrees(t)[0]].append(t)
Er={d:add(R(t) for t in same[d]) for d in CLS}                        # E_d 1   (nine partners of weight 1/540)
Et={d:add(T(t,0) for t in same[d]) for d in CLS}                      # E_d t_i
Eq={d:lin(*((10,sq(d,h)) for h in part[d])) for d in CLS}             # E_d q_Y(i)
Etq={d:lin(*((10,en(d,h)) for h in part[d])) for d in CLS}            # E_d t_i q_Y(i)
Em={d:lin(*((10,T(EC[d,h],1)) for h in part[d])) for d in CLS}        # E_d m_Y(i), m_Y = sum of t over N_Y(i)
Etm={d:lin(*((20,hp(d,h)) for h in part[d])) for d in CLS}            # E_d t_i m_Y(i)
Ett={d:lin((2,var('d19','half_second',min(d,rev(d))))) for d in CLS}  # E_d t_i^2
CAP={}
for d in CLS:
    a,b=sorted(d); T0={(2,2):(25,27),(2,3):(40,39),(2,4):(28,27),(2,5):(40,39),(3,5):(200,189),(4,5):(40,39),(2,6):(25,27),(3,6):(25,27),(2,7):(20,27),(3,7):(2,3),(2,8):(14,27),(4,6):(50,69),(5,5):(20,27)}
    CAP[d]=((80,297) if b==9 else (2,5)) if a==1 else T0.get((a,b),(10,9))
def label(t):
    d,e=degrees(t); n,m=t[2][1][2],t[2][2][2]; p=(srt(d,e),(n,m)); q=(srt(rev(d),rev(e)),(m,n)); return min(p,q),(int(q<p),0 if p==q else int(p<q))      # name, index of the norms for Y and Z
# ---- expected rows:  dict name of the row -> form (or matrix, or set of admissible variants)
def E_d19_43(): 
    for d,h in EC: a,b=CAP[d]; yield (d,h,0),lin((a,sq(d,h)),(-b,en(d,h))); yield (d,h,1),lin((a,T(EC[d,h],1)),(-2*b,hp(d,h)))
def E_d19_48():
    K={2:(7,48),3:(27,169),4:(11,75),5:(20,169)}
    for d,h in EC:
        if d[0]==2 and d[1] in K: a,b=CAP[d]; k,l=K[d[1]]; yield (d,h),lin((9*l*a-10*b*k,sq(d,h)),(-9*l*b,en(d,h)),(9*b*k,en(h,d)))
def E_d19_51():
    for d,h in EC:
        if d<=h: (a,b),(c,f)=CAP[d],CAP[h]; t=EC[d,h]; yield (d,h),lin((a*c,R(t)),(-b*c,T(t,0)),(-a*f,T(t,1)),(2*b*f,hp(d,h)))
def G_d19_52():
    for d,h in EC:
        if d<=h: x=REI(EC[d,h]); yield (d,h),[[sq(d,h),x],[x,lin((2,hp(d,h)))]]
def defect(d): return add(lin((1000,R(EC[d,h])),(-900,T(EC[d,h],0)),(-900,T(EC[d,h],1)),(1620,hp(d,h))) for h in part[d])       # 100 E_d sum over N_Y(i) of delta_i delta_j
def E_d19_63():
    for d in CLS: yield d,lin((100,Er[d]),(-90,Et[d]),(-1,defect(d)))
def E_d19_70():
    for d in CLS:
        if d<=rev(d): e=rev(d); a,b=CAP[d]; yield d,lin((a,Er[d]),(-a,Eq[d]),(-a,Eq[e]),(-b,Et[d]),(b,Etq[d]),(b,Etq[e]))
def G_d19_71():
    for d in CLS:
        if d<=rev(d): e=rev(d); yield d,[[lin((1,Er[d]),(-1,Eq[d]),(-1,Eq[e])),Et[d]],[Et[d],lin((10,Et[d]),(-1,Etm[d]),(-1,Etm[e]))]]
def E_d19_73(): yield 'all',lin((20,one),(-3,add(defect(d) for d in CLS)))
def sectors(d):
    """(k, E q, E tq, E m, E tm) for N_Y(i), N_Z(i) and the rest; for d=(k,k) the first two agree"""
    e=rev(d); out=[(d[0],Eq[d],Etq[d],Em[d],Etm[d])]
    if d!=e: out.append((d[1],Eq[e],Etq[e],Em[e],Etm[e]))
    out.append((11-d[0]-d[1],lin((1,Er[d]),(-1,Eq[d]),(-1,Eq[e])),lin((1,Et[d]),(-1,Etq[d]),(-1,Etq[e])),lin((10,Er[d]),(-1,Em[d]),(-1,Em[e])),lin((10,Et[d]),(-1,Etm[d]),(-1,Etm[e])))); return out
def E_var_32():
    for d in CLS:
        if d<=rev(d): a,b=CAP[d]; yield d,lin((a,Et[d]),(-b,Ett[d]))
def E_var_48():
    for d in CLS:
        if d<=rev(d):
            a,b=CAP[d]
            for n,(k,q,tq,m,tm) in enumerate(sectors(d)): yield (d,n,k),lin((10*k*a,q),(-9*a,Et[d]),(-10*k*b,tq),(9*b,Ett[d]))
def G_var_49():
    for d in CLS:
        if d<=rev(d):
            for n,(k,q,tq,m,tm) in enumerate(sectors(d)):
                j=lin((10*k,Et[d]),(-9,tm)); yield (d,n,k),[[lin((10*k,tq),(-9,Ett[d])),j,{},{}],[j,lin((10*k,m)),lin((9,tm)),lin((9,m))],[{},lin((9,tm)),lin((9,Ett[d])),lin((9,Et[d]))],[{},lin((9,m)),lin((9,Et[d])),lin((9,Er[d]))]]
def G_var_57():
    for d in CLS:
        if d<=rev(d): e=rev(d); x=lin((1,Et[d]),(-1,Etq[d]),(-1,Etq[e])); yield d,[[Ett[d],Etq[d],Etq[e],x],[Etq[d],Eq[d],{},{}],[Etq[e],{},Eq[e],{}],[x,{},{},lin((1,Er[d]),(-1,Eq[d]),(-1,Eq[e]))]]
def parts(t):
    k,(i,j)=label(t); k=(0,k); n,m=t[2][1][2],t[2][2][2]; pr=lin((2,var('four','product',k))); A=lin((40,path(t,1)),(40,path(t,2)),(-9,pr)); return k,i,j,n,m,pr,A
def orbits():
    """same-context types up to S and X"""
    o=defaultdict(list)
    for t in SAME: o[label(t)[0]].append(t)
    for k,L in o.items(): assert {f for t in L for f in (t,S(t),X(t),S(X(t)))}==set(L) and len({FULL[t][0] for t in L})==1
    return o
def E_cur_46():
    for k0,L in orbits().items():
        t=L[0]; k,i,j,n,m,pr,A=parts(t); yield k0,lin((100,R(t)),(-90,T(t,0)),(-90,T(t,1)),(81,pr),(-100,var('four','path_norm',k)))
def G_cur_47():
    for k0,L in orbits().items():
        def one_(t): k,i,j,n,m,pr,A=parts(t); return [[lin((10,T(t,0)),(-9,pr)),A],[A,lin((10,T(t,1)),(-9,pr))]]
        yield k0,{canon(one_(t)) for t in L}
def E_cur_49():
    for k0,L in orbits().items():
        t=L[0]; yield (k0,'both'),[lin((16,R(t)),(-9,T(t,0)),(-9,T(t,1)),(54,path(t,a))) for a in (1,2)]
def G_cur_62():
    for k0,L in orbits().items():
        def one_(t):
            k,i,j,n,m,pr,A=parts(t); x,y=lin((10,cross(t,1))),lin((10,cross(t,2))); z={}
            u=lin((10,var('four','norm',k,i))) if n else z; v=lin((10,var('four','norm',k,j))) if m else z; g=lin((10,var('four','mix',k))) if n and m else z; a=lin((10,var('four','path_mix',k,i))) if n else z; b=lin((10,var('four','path_mix',k,j))) if m else z
            B=[[lin((10,pr)),x,y,A],[x,u,g,a],[y,g,v,b],[A,a,b,lin((10,var('four','path_norm',k)))]]; I=[q for q,w in enumerate((1,n,m,1)) if w]; return [[B[p][q] for q in I] for p in I]
        yield k0,{canon(one_(t)) for t in L}
def Kd(d): 
    """E_d sum over j in X other than i of Re conj<g_j|P_Y|g_i><g_j|4E^2|g_i>"""
    out=[]
    for t in same[d]:
        k,(i,j)=label(t)
        if t[2][1][2]: out.append((9,var('four','path_mix',(0,k),i)))
    return lin(*out)
def Ud(d): return lin(*((9,var('four','path_norm',(0,label(t)[0]))) for t in same[d]))
def E_cur_69(): yield 'all',lin(*((60,Kd(d)) for d in CLS),*((-54,Etq[d]) for d in CLS),(-16*32,var('four','fifth')),(54,one))
def E_cur_71():
    D,C,Qs=[lin((32,var('four','sum',c))) for c in 'DCQ']; X5=lin((32,var('four','fifth'))); Y=add(lin((100,Er[d]),(-180,Et[d]),(81,Ett[d]),(100,Ud(d))) for d in CLS)
    yield 'all',lin((1600,X5),(-160,D),(-320,C),(80,Qs),(-2070,one),(-3,Y))
def table(d,h):
    """100 * averages over the edges of the class (d<=h) of Re conj(c_a) c_b, c=(<g_j|g_i>, <g_j|psi><psi|g_i>, <g_j|U>, <g_j|V>, <g_j|z>)"""
    f=lambda a:(0,1,2,4,3)[a]; s=lambda a:-1 if a>2 else 1
    def ent(a,b):
        a,b=min(a,b),max(a,b)
        if (a,b)==(0,0): return lin((100,sq(d,h)))
        if (a,b)==(0,1): return lin((10,REI(EC[d,h])))
        if (a,b)==(1,1): return lin((2,hp(d,h)))
        for x,y,w in ((a,b,1),(min(f(a),f(b)),max(f(a),f(b)),s(a)*s(b))):
            if ('four','edge_comm',d,h,x,y) in ids: return lin((10*w,var('four','edge_comm',d,h,x,y)))
        raise KeyError
    return [[ent(a,b) for b in range(5)] for a in range(5)]
def quad(g,a,b): return lin(*((x*y,g[i][j]) for i,x in enumerate(a) for j,y in enumerate(b) if x*y))
W4=(1,-9,-4,-4,4)
def E_pc_26():
    for d,h in EC:
        if d<=h: t=EC[d,h]; yield (d,h),lin((100,R(t)),(-90,T(t,0)),(-90,T(t,1)),(162,hp(d,h)),(-1,quad(table(d,h),W4,W4)))
def G_pc_18():
    for d,h in EC:
        if d<=h: t=EC[d,h]; u=quad(table(d,h),(0,1,0,0,0),W4); y=lin((18,hp(d,h))); yield (d,h),[[lin((10,T(t,0)),(-1,y)),u],[u,lin((10,T(t,1)),(-1,y))]]
def edge_sum(d):
    """10 * E_d of the sum over j in N_Y(i) of the same products"""
    f=(0,1,2,4,3); s=(1,1,1,-1,-1); g=[[[] for _ in range(5)] for _ in range(5)]
    for h in part[d]:
        if d<=h: t=table(d,h); [g[a][b].append((1,t[a][b])) for a in range(5) for b in range(5)]
        else: t=table(h,d); [g[a][b].append((s[a]*s[b],t[f[a]][f[b]])) for a in range(5) for b in range(5)]
    return [[lin(*x) for x in r] for r in g]
def rest_sum(d):
    """10 * E_d of the sum over the j in Y outside N_Y(i), with w=P_Y P_Z g_i in place of g_i: the first two rows from <w|w>, <w|psi>, <w|U>, <w|V>, <w|z>"""
    e=rev(d); h=edge_sum(d); V=lambda x:lin((10,var('four','C',x))); uz=lambda x:lin((10,var('four','comm_uz',x))); uw=lambda x:lin((10,var('four','comm_uw',x))); X5=lin((10,var('four','X',min(d,e)))); p=Et[d]
    n=[[None]*5 for _ in range(5)]; n[0]=[V(e),p,lin((-1,uw(d))),lin((1,V(e)),(-1,uz(e))),X5]; n[1]=[p,lin((1,p),(-1,h[1][1])),lin((-1,h[1][2])),lin((-1,h[1][3])),lin((1,p),(-1,h[1][4]))]
    for a in range(2,5):
        for b in range(2): n[a][b]=n[b][a]
        for b in range(a,5): n[a][b]=n[b][a]=lin((10,var('four','nonedge_comm',d,a,b)))
    return n
def G_pc_50():
    for d in CLS:
        e=rev(d); k=d[0]; u=lin((100*k,Er[d]),(-90,Em[d])); v=lin((10*k,Et[d]),(-9,Etm[d])); b=lin((100*k,Eq[d]),(-720,var('four','qm',d,1))); c=lin((100*k,Eq[e]),(-720,var('four','qm',e,0)))
        for edge in (1,0):
            g=edge_sum(d) if edge else rest_sum(d)
            cols=((0,3,2,2,-2),(1,-3,-2,0,2),(0,-3,0,-2,0)) if edge else ((-1,3,2,2,-2),(0,-3,-2,0,2),(3,-3,0,-2,0))
            uu,vv,bb,cc=(u,v,b,c) if edge else (lin((100,Er[d]),(-1,u)),lin((10,Et[d]),(-1,v)),lin((100,Eq[d]),(-1,b)),lin((100,Eq[e]),(-1,c)))
            dia=(lin((1,uu),(-1,bb),(-1,cc)),bb,cc); s=(-1,1,1)
            yield (d,edge),[[lin((1,dia[x] if x==y else {}),(-s[x]*s[y],vv),(-10,quad(g,cols[x],cols[y]))) for y in range(3)] for x in range(3)]
def canon(f): return tuple(tuple(tuple(sorted((i,int(c)) for i,c in e.items() if c)) for e in r) for r in f) if isinstance(f,list) else tuple(sorted((i,int(c)) for i,c in f.items() if c))
EXP={('G','d19.py:apply:52'):G_d19_52,('G','d19.py:apply:71'):G_d19_71,('I','d19.py:apply:43'):E_d19_43,('I','d19.py:apply:48'):E_d19_48,('I','d19.py:apply:51'):E_d19_51,('I','d19.py:apply:63'):E_d19_63,('I','d19.py:apply:70'):E_d19_70,('I','d19.py:apply:73'):E_d19_73,
('G','variance19.py:apply:49'):G_var_49,('G','variance19.py:apply:57'):G_var_57,('I','variance19.py:apply:32'):E_var_32,('I','variance19.py:apply:48'):E_var_48,
('E','curvature.py:apply:69'):E_cur_69,('G','curvature.py:apply:47'):G_cur_47,('G','curvature.py:apply:62'):G_cur_62,('I','curvature.py:apply:46'):E_cur_46,('I','curvature.py:apply:49'):E_cur_49,('I','curvature.py:apply:71'):E_cur_71,
('G','pair_charge.py:add:18'):G_pc_18,('G','pair_charge.py:grouped:50'):G_pc_50,('I','pair_charge.py:profile:26'):E_pc_26}
def expand(f):
    """name -> set of admissible canonical forms"""
    out={}
    for k,v in f():
        if isinstance(v,set): out[k]=v
        elif isinstance(k,tuple) and k[-1]=='both': out[k[0],0]={canon(v[0])}; out[k[0],1]={canon(v[1])}
        else: out[k]={canon(v)}
    return out
if __name__=='__main__':
    print('types',len(FULL),'same context',len(SAME),'edges',len(EDGE),'classes',len(CLS)); allok=True
    for key in MINE:
        rows=M.rows(*key); exp=expand(EXP[key]); inv=defaultdict(list)
        for k,v in exp.items():
            for c in v: inv[c].append(k)
        used=Counter(); wrong=[]
        for r in rows:
            c=canon(r.form); ks=inv.get(c,[]); free=[k for k in ks if not used[k]]
            if free: used[free[0]]+=1
            else: wrong.append(r)
        ok=not wrong and len(used)==len(exp)==len(rows) ; allok&=ok
        print(key[0],key[1],'rows',len(rows),'expected',len(exp),'matched',len(used),'unmatched stored',len(wrong),'missing',len(exp)-len(used),'distinct forms',len({canon(r.form) for r in rows}),'OK' if ok else 'DIFFERENT')
        for r in wrong[:3]: print('   ',r.index,{k:v for k,v in r.loc.items() if k in('d','h','k','p','label')})
    print('ALL ROWS AS STATED' if allok else 'SOME ROWS DIFFER')
