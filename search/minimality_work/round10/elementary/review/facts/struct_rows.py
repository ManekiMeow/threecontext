"""Every row of the lines that apply a fact to a single pair type t has exactly the coefficients of the fact, and the type satisfies its hypothesis (also for the types that random graphs never show).
Variables of a type: (t,'r') frequency, (t,0) and (t,1) averages of 10 p_i and 10 p_j, (t,k,k) average of 10 times the mass of cell k; cells are numbered 3,4,... over the nonempty classes (only i, only j, both) of contexts 0,1,2."""
import sys; HERE='/tmp/claude-0/s/787916103361/scratchpad/review/facts'; sys.path[:0]=['/tmp/claude-0/s/787916103361/scratchpad/review',HERE]
from bench import *; from fractions import Fraction as Q; from math import comb; from collections import Counter; import typelist
ns={}; exec(open(HERE+'/caps.py').read().split("if __name__")[0],ns); CAP=ns['table']()
def cap10(d):
    a,b=sorted(d); v=CAP[a,b][0]; return min(v,Q(2,5)) if a==1 else v
M=Model(); LIST=typelist.mine(); seen=Counter(); inlist=Counter(); bad=[]; twoleaf=Counter()
def orbit(k):
    c,edge,n=k; f=lambda t:(t[1],t[0],t[2]); L=[n,(n[0],n[2],n[1]),(n[0],f(n[1]),f(n[2])),(n[0],f(n[2]),f(n[1]))] if c==(0,0) else [n,(f(n[1]),f(n[0]),f(n[2]))]; return min((c,edge,x) for x in L)
GOOD={orbit(k) for k in LIST}
for l in ('elem.py:profile:75','elem.py:profile:81','elem.py:profile:84','elem.py:profile:87','projections.py:pair_block:112'):
    for r in M.rows('I',l):
        nm=M.names(r.form); T={v[0] for v in nm}; assert len(T)==1; t=T.pop(); c,edge,n=t; form={v[1:]:w for v,w in nm.items()}; seen[l]+=1; inlist[l]+=orbit(t) in GOOD
        one=sum(1 for v in form if v!=('r',)); deg=lambda s:tuple(n[a][s]+n[a][2]+int(bool(edge) and c[1-s]==a) for a in range(3) if a!=c[s])
        def is_(R,A,B):
            """form == R r + A t_i + B t_j; if exchanging i and j maps the type to itself the two averages are the same variable"""
            want={('r',):R,(0,):A,(1,):B}; want={k:v for k,v in want.items() if v}
            if form==want: return True
            f=lambda x:(x[1],x[0],x[2]); selfdual=c==(0,0) and tuple(sorted(n[1:])) in (tuple(sorted((f(n[1]),f(n[2])))),) or c==(0,1) and n==(f(n[1]),f(n[0]),f(n[2]))
            return selfdual and form=={('r',):R,(0,):A+B}
        if l.endswith(':75'): ok=c==(0,0) and (n[1][0]==0 or n[1][1]==0 or n[2][0]==0 or n[2][1]==0) and is_(16,-9,-9)
        elif l.endswith(':112'): ok=c==(0,0) and n[1][2]==n[2][2]==0 and (is_(10,-9,-1) or is_(10,-1,-9))
        elif l.endswith(':84'):
            ok=False
            for h in (0,1):
                if bool(edge) and (deg(h)[0] if h==0 else deg(1)[0])==1:        # deg(0)[0]: neighbours of i in the context of j; deg(1)[0]: neighbours of j in the context of i
                    ok|=is_(10,-4 if h==0 else -9,-9 if h==0 else -4) or is_(128,-125 if h==0 else -99,-99 if h==0 else -125)
        elif l.endswith(':87'):
            ok=False
            for h in (0,1):
                v=cap10(deg(h)); ok|=is_(v.numerator,-v.denominator if h==0 else 0,-v.denominator if h==1 else 0)
        else:
            ok=False
            for a in range(3):
                for b in range(3):
                    if a==b or n[a][2]==0 or c[1]==a or c[1]==b and c==(0,1) or a==0 or b==0: continue
                    m=n[a][2]; u=10-sum(n[b]); need=m-sum(comb(u,z) for z in range(3,u+1)); cell=3+sum(1 for x in range(a+1) for k in range(3) if n[x][k] and (x,k)<(a,2))
                    if need>0 and (form=={('r',):150*m-10*need,(cell,cell):-135} or u==1 and form=={('r',):250*m-160,(cell,cell):-225}): ok=True
        if not ok: bad.append((l,t,form))
print('rows',dict(seen)); print('of them with pair types of the list',dict(inlist)); print('not of the expected form:',len(bad),bad[:4])
