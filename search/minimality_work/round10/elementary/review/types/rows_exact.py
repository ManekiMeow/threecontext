"""Every row of the thirteen code lines of part 'types' is rebuilt from the statements in REPORT.md with the own description of the variables (own.py) and
compared with the stored model, coefficient by coefficient.  No graphs, no rounding: all rows, also those of types that never occur.
usage: python3 rows_exact.py"""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from own import *
from collections import Counter
from math import comb
from fractions import Fraction as Q
import pickle
ROWS=SCR+'/review/rows/'
load=lambda k,l:pickle.load(open(ROWS+k+'_'+l.replace(':','_')+'.pkl','rb'))
fz=lambda f:frozenset(clean(f).items())
def compare(kind,line,mine):
    """mine: list of forms (or matrices).  Multisets must agree exactly"""
    st=load(kind,line); g=(lambda M:tuple(tuple(fz(e) for e in r) for r in M)) if kind=='G' else fz
    a=Counter(g(f) for _,f,_ in st); b=Counter(g(f) for f in mine); d1,d2=a-b,b-a
    print(f'{kind} {line}: stored {sum(a.values())} rows ({len(a)} different), rebuilt {sum(b.values())}, stored but not rebuilt {sum(d1.values())}, rebuilt but not stored {sum(d2.values())}',flush=True)
    return d1,d2
Wt=(freq,lambda q:entry(q,'i','i'))                     # weights 1 and 10 p_i
S=lambda d:BYDEG[0,d]; X=lambda d:BYDEG[1,d]           # names with first event in degree class d, second event in the same / another context
ej=lambda q:degrees(q)[1]                               # (d_B(j),d_C(j)) in S,  (d_A(j),d_C(j)) in X
isleaf=lambda e:min(e)==1
bad=[]
def run(kind,line,mine): bad.append(compare(kind,line,mine)); return bad[-1]
if __name__=='__main__':
    # 99: sum_{j in A} d_B(j) = sum_{y in B} d_A(y)
    out=[]
    for d in DEG:
        for w in Wt:
            f=F()
            for q in S(d): f.plus(w(q),9*ej(q)[0]+d[0])
            for q in X(d): f.plus(w(q),-10*ej(q)[0])
            out.append(f)
    run('E','elem.py:counts:99',out)
    # 100: sum_{y in B} d_C(y) = sum_{z in C} d_B(z)
    out=[]
    for d in DEG:
        if d[0]<d[1]:
            for w in Wt:
                f=F()
                for q in X(d): f.plus(w(q),ej(q)[1])
                for q in X(d[::-1]): f.plus(w(q),-ej(q)[1])
                out.append(f)
    run('E','elem.py:counts:100',out)
    # 93: 10 (1 - 9 p_i - p(far events of A))
    out=[]
    for d in DEG:
        f=F()
        for q in S(d):
            f.plus(freq(q),10); f.plus(entry(q,'i','i'),-9)
            if q[2][1][2]==q[2][2][2]==0: f.plus(entry(q,'j','j'),-9)
        out.append(f)
    run('I','elem.py:build:93',out)
    # 102, 103: at most one leaf in each context
    out=[]; o3=[]
    for d in DEG:
        for w in Wt:
            q0=F()
            for q in S(d): q0.plus(w(q))
            if not isleaf(d):
                f=F(q0)
                for q in S(d):
                    if isleaf(ej(q)): f.plus(w(q),-9)
                out.append(f)
            for dd in (d,d[::-1]):
                f=F(q0)
                for q in X(dd):
                    if isleaf(ej(q)): f.plus(w(q),-10)
                o3.append(f)
    run('I','elem.py:counts:102',out); run('I','elem.py:counts:103',o3)
    f=F({0:-1})
    for d in DEG:
        if isleaf(d):
            for q in S(d): f.plus(freq(q),30)
    run('I','elem.py:problem:110',[f])
    # one type at a time: one row per type up to symmetry
    T0=[q for q in REPS if q[0][1]==0]; o75=[]; o81=[]; o84=[]
    for q in T0:
        _,b,c=q[2]
        if 0 in b[:2] or 0 in c[:2]: o75.append(F(freq(q)).plus(freq(q),15).plus(entry(q,'i','i'),-9).plus(entry(q,'j','j'),-9))
        for x,y,n in ((b,c,1),(c,b,2)):
            m=x[2]; u=10-sum(y)
            if m and u<8:
                need=m-sum(comb(u,k) for k in range(3,u+1)); s=('S',n,3)
                if need>0: o81.append(F().plus(freq(q),150*m-10*need).plus(entry(q,s,s),-135) if u!=1 else F().plus(freq(q),250*m-160).plus(entry(q,s,s),-225))
    run('I','elem.py:profile:75',o75); run('I','elem.py:profile:81',o81)
    for q in REPS:
        if q[1]:
            d,e=degrees(q)
            for u,x,y in ((d,'i','j'),(e,'j','i')):
                if u[0]==1: o84+=[F().plus(freq(q),10).plus(entry(q,x,x),-4).plus(entry(q,y,y),-9),F().plus(freq(q),128).plus(entry(q,x,x),-125).plus(entry(q,y,y),-99)]
    run('I','elem.py:profile:84',o84)
    # 87: caps.  The numbers are checked in caps.py; here only the shape: a freq - b 10p with a/b = CAP(class)
    from caps import CAP
    o87=[]
    for q in REPS:
        for s,e in zip('ij',degrees(q)):
            v=CAP[tuple(sorted(e))]
            if v is not None: o87.append(F().plus(freq(q),v.numerator).plus(entry(q,s,s),-v.denominator))
    run('I','elem.py:profile:87',o87)
    # capacity: triples i in A, z in B adjacent to i, j adjacent to z in A minus i (t=0) or in C (t=1); D(z)=d_C(z) (t=0), d_A(z) (t=1); cap(i,j)=10-|N_C(i) u N_C(j)| or 10-d_A(j)
    blocks=[]; ineq=[]
    for d in DEG:
        for t in (0,1):
            left=[]; right=[]
            for q in X(d):
                if not q[1]: continue
                a,c=ej(q); mult=c if t else a-1                     # number of events j for the pair i,z
                if mult: left.append((a if t else c,mult*10,q))
            for q in (X(d[::-1]) if t else S(d)):
                n=q[2][2] if t else q[2][1]; m=n[2]
                if m: right.append((10-ej(q)[0] if t else 10-sum(q[2][2]),q,m))
            if not left or not right: continue
            top=max(k for k,_,_ in left)
            for b in sorted({k for k,_,_ in right}):
                if b>=top: continue
                f=[F() for _ in range(5)]
                for k,c,q in left:
                    if k<=b:
                        for g,v in zip(f,(freq(q),entry(q,'i','i'),entry(q,'j','j'),entry(q,'i','j'),{IDS['energy',q[2]]:1})): g.plus(v,c)
                for k,q,m in right:
                    if k<=b:
                        s=('S',1+t,3); p=('P','i',1+t,3)
                        for g,v,c in zip(f,(freq(q),entry(q,'i','i'),entry(q,s,s),entry(q,'i',s),entry(q,p,p)),(m,m,1,1,1)): g.plus(v,-c*(9+t))
                r,pi,pz,x,en=f
                blocks.append([[pz,x],[x,en]]); ineq+=[r,F().plus(r,10).plus(pi,-9),F().plus(r,10).plus(pz,-9),F(pi).plus(en,-1)]
    run('G','marginals.py:capacity:83',blocks); run('I','marginals.py:capacity:82',ineq)
    # fan
    out=[]
    for d in DEG:
        Zs=(lambda q:N(q,'i',1),lambda q:N(q,'i',2),lambda q:PR(q,'i',2))
        for Zf in Zs[1:]:
            f=F()
            for q in S(d): f.plus(inner(q,Zf(q),N(q,'j',1)),9)
            for q in X(d): f.plus(inner(q,Zf(q),['j']),-10*ej(q)[0])
            out.append(f)
        for Zf in Zs:
            f=F()
            for q in X(d): f.plus(inner(q,Zf(q),N(q,'j',0)),10)
            for q in S(d): f.plus(inner(q,Zf(q),['j']),-9*ej(q)[0]); f.plus(inner(q,Zf(q),['i']),-d[0])
            out.append(f)
        f=F()
        for q in X(d): f.plus(inner(q,Zs[0](q),N(q,'j',2)))
        for q in X(d[::-1]): f.plus(inner(q,Zs[1](q),['j']),-ej(q)[1])
        out.append(f)
        f=F()
        for q in X(d): f.plus(inner(q,Zs[0](q),PR(q,'j',2)),10); f.plus(inner(q,Zs[0](q),['psi']),-1)
        out.append(f)
    run('E','fan.py:apply:127',out)
    print('rows that differ:',sum(sum(a.values())+sum(b.values()) for a,b in bad))
