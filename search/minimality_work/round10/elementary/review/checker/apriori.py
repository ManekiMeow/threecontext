"""A priori intervals for every variable of the model, from the definitions in control/evalmodel.py and from three facts only:
   (P) 0 < p_i <= 1/9,  (S) in every context the f_i are orthogonal with sum psi, |psi|=1,  (C) |<u,v>| <= |u||v|, projections do not increase norms.
   Every variable is an average over pairs (i,j) or over roots i; the average runs over an event (a set of pair types or of degree classes).
   cls(name) = (dest, set of names of pair types that contribute)   or None for all pairs.    bound(name) = (lo,hi), exact rationals, such that  lo*q <= x <= hi*q,  q = probability of that event <= 1."""
from fractions import Fraction as F
from math import isqrt
import mytypes as T
def root_up(x):
    """rational upper bound of sqrt(x)"""
    x=F(x); s=10**6; return F(isqrt(x.numerator*s*s//x.denominator)+1,s)
P=F(1,9); X9=10*P                                           # 10 p <= 10/9
mass=lambda n:min(F(1),n*P)                                 # total probability of n events of one context
def wname(d): return 0 if d[0]<=2 else 1 if d[1]<=2 else 2 if d==(3,3) else 3 if d[0]==3 else 4
clip4=lambda d:tuple(min(4,x) for x in d)
def cells(n): return [(a,k) for a in range(3) for k in (1,2,3) if n[a][k-1]]
def whole(k,cell,s):
    """is the cell (context a, mask) the complete neighbourhood of root s in context a?"""
    c,edge,n=k; a,mask=cell; own=1<<s; assert mask&own; return c[s]!=a and n[a][own-1]*(mask!=own)+n[a][2]*(mask!=3)==0 and not(edge and c[1-s]==a)
def vanishes(q):
    """variables that vanish by definition because the graph has no triangle: for a root with a single neighbour y in B, P_B g and S_B are multiples of f_y, and <f_y|P_A P_C f_y>=0"""
    if q[0]!='four' or q[1] not in ('word','comm_uz','incA') or q[2][0]!=1: return False
    return q[1]=='comm_uz' or q[1]=='word' and q[3]=='bacb' or q[1]=='incA' and q[3] in (1,3) and q[4] in (5,7)
def bound(q):
    h=q[0]
    if isinstance(h,tuple):                                 # Gram entries 10 Re<u,v> of psi, f_i, f_j, sums over cells, projections of f_i, f_j to cells; times the indicator of the type
        c,edge,n=h; C=cells(n); u=q[1]
        if u=='r': return F(0),F(1)
        if u=='x': return -X9,X9
        if u=='norm': return F(0),X9                        # 10 |P_T f_s|^2 <= 10 p
        if u=='cross': return -X9,X9
        size=lambda a:mass(n[C[a-3][0]][C[a-3][1]-1])       # |S|^2 for the sum over a cell
        if u=='entry':
            v,b=q[2:]; assert v>=3+len(C) and 3<=b<v; s=root_up(P*(size(b) if b<3+len(C) else P)) if b<3+len(C) else P; return -10*s,10*s
        if len(q)==2: assert u in (0,1); return F(0),X9
        a,b=q[1:]; assert 3<=a<3+len(C)
        if a==b: return F(0),10*size(a)
        if b in (1,2) and whole(h,C[a-3],b-1): return F(0),X9       # S = sum of all neighbours of the root in one context: <S,f_s>=<psi,f_s>=p_s
        s=root_up(size(a)*(P if b in (1,2) else size(b))); assert 1<=b<a; return -10*s,10*s
    if h=='moment':
        m=len(q[3])                                          # 10 p_i averages to 1 over the events of a context; |10 Re<f_i,f_j>| <= 10 sqrt(p_i p_j) averages to at most 1
        if q[1:]==((0,1),((0,1),),(0,1)): return F(0),F(1,10)  # sum over i in A, j in B of <f_i|f_j> = <psi|psi> = 1: the value is exactly 10/100
        return (F(0),F(1)) if m<=1 else (F(-1),F(1))
    if h=='energy': return F(0),X9
    if h=='twice':                                          # 10 Re<V_a,V_b>; V_1..V_8 = S_B, S_C, P_B f, P_C f, P_C S_B, P_B S_C, P_C P_B f, P_B P_C f
        d,(a,b)=q[1:]; s2=lambda k:[mass(d[0]),mass(d[1]),P,P,mass(d[0]),mass(d[1]),P,P][k-1]; s=root_up(s2(a)*s2(b)); return (F(0) if a==b else -10*s),10*s
    if h=='d19': return {'square':(F(0),F(1)),'half_product':(F(0),X9*X9/2),'half_second':(F(0),X9*X9/2)}[q[1]]
    assert h=='four'; u=q[1]; one=F(1)
    if u in ('product','edge2','marked_energy'): return F(0),X9*X9/2
    if u in ('norm','edge4','diag','diag_mix','C','intra','inter'): return F(0),one
    if u in ('mix','X','comm_uz','comm_uw','word'): return -one,one
    if u=='incA':                                           # Re<P_A V_a,P_A V_b>, V_0..V_8 = f, S_B, S_C, P_B f, P_C f, P_C S_B, P_B S_C, P_C P_B f, P_B P_C f
        d,a,b=q[2:]; n2=[P,mass(d[0]),mass(d[1]),P,P,mass(d[0]),mass(d[1]),P,P]; s=root_up(n2[a]*n2[b]); return (F(0) if a==b else -s),s
    if u=='path_norm': return F(0),F(81)                    # |eps| <= 4*2+9*(1/9)
    if u=='path_mix': return -F(9),F(9)
    if u=='nonedge_comm': return (F(0) if q[3]==q[4] else -one),one
    if u=='edge_comm':
        w=lambda a:X9 if a==1 else F(10); s=w(q[4])*w(q[5])/10; return (F(0) if q[4]==q[5] else -s),s
    if u in ('mass2','mass_mix'): return F(0),F(100,64)
    if u=='qm': return F(0),F(10,8)
    if u=='swap': return (F(0) if q[4]=='norm' else -one),one
    if u=='pathcov': m=q[3][1]; return [(F(0),F(40,81)*m),(-F(20,81)*m,F(20,81)*m),(F(0),F(10,81)*m)][q[4]]
    if u=='sum': return {'Q':(F(0),F(60,32)),'C':(F(0),F(60,32)),'D':(F(-30,32),F(61,32))}[q[2]]
    if u=='fifth': return F(-60,64),F(60,64)
    raise KeyError(q)
class Classes:
    """which pair types contribute to a variable; names = all names of pair types (all orientations)"""
    def __init__(s,allnames):
        s.edge={}; s.lab={}; s.swap={}; s.pc={}; s.root={}; s.near={}
        for k in allnames:
            c,edge,n=k; d,e=T.degrees(k)
            if edge: s.edge[d,e]=k; s.near.setdefault((d,wname(e)),set()).add(k); continue
            dest=c[1]; a=tuple(z[2] for z in n[1+dest:]); label=(tuple(sorted((d,e))),a)
            if dest==0: label=min(label,(tuple(sorted((d[::-1],e[::-1]))),a[::-1])); s.root.setdefault(d,set()).add(k)
            s.lab.setdefault((dest,label),set()).add(k)
            o=tuple(min(4,max(3,x)) for x in d); w=((e if dest==0 else (0,e[1])),a,o); s.swap.setdefault((dest,w),set()).add(k)
            if dest: s.pc.setdefault((tuple(sorted((clip4(d),clip4(e)))),n[2][2]),set()).add(k)
    def __call__(s,q):
        h=q[0]
        if isinstance(h,tuple): return h[0][1],{h}
        if h=='moment': return None
        if h=='energy': return 1,{((0,1),((0,1),),q[1])}
        if h=='twice': return 0,s.root.get(q[1],set())
        if h=='d19': return (0,s.root.get(q[2],set())) if q[1]=='half_second' else (1,{s.edge[q[2]]})
        u=q[1]
        if u in ('sum','fifth'): return None
        if u=='edge2' or u=='edge_comm': return 1,{s.edge[q[2],q[3]]}
        if u in ('edge4','marked_energy'): return 1,{s.edge[q[2]]}
        if u in ('product','norm','mix','path_norm','path_mix'):   # the average over ONE of the names with this label; they form one orbit and have equal frequencies
            S=s.lab[q[2]]; k=min(S); assert S==T.images(k); return q[2][0],{k}
        if u=='swap':
            k=q[3]; r=set(s.swap.get((q[2],k),set()))
            if q[4]=='mix': r|=s.swap.get((q[2],(k[0][::-1],k[1][::-1],k[2][::-1])),set())     # one variable for both orders of the two contexts
            return q[2],r
        if u=='pathcov': return 1,s.pc.get(q[3],set())
        if u in ('intra','inter'):
            # root of class d with neighbours of the classes a and b
            d,a,b=q[2:]; A=s.near.get((d,a),set()); B=s.near.get((d if u=='intra' else d[::-1],b),set()); return 0,('both',A,B,d)
        return 0,s.root.get(q[2],set())                      # diag, diag_mix, C, X, comm_uz, comm_uw, mass2, mass_mix, qm, word, nonedge_comm, incA
