"""Every stored row that was written with a degree cap: the numbers used are the proven ones (caps.py).
Also the refined cap of d19.py line 48: for degrees (2,b) and one of the two neighbours j:  10 p_i <= cap - (l^2-n^2)(10/9 - 10 p_j), (l,m,n) the weights that prove the cap at x=2/9."""
import sys; HERE='/tmp/claude-0/s/787916103361/scratchpad/review/facts'; sys.path[:0]=['/tmp/claude-0/s/787916103361/scratchpad/review']
from bench import *; from fractions import Fraction as Q; from collections import Counter,defaultdict
ns={}; exec(open(HERE+'/caps.py').read().split("if __name__")[0],ns); CAP=ns['table']()
def cap10(d):
    a,b=sorted(d); v=CAP[a,b][0]; return min(v,Q(2,5)) if a==1 else v
USE=[('d19.py:apply:43','a','b','d'),('d19.py:apply:48','a','b','d'),('d19.py:apply:51','a','b','d'),('d19.py:apply:51','c','f','h'),('d19.py:apply:70','a','b','d'),('variance19.py:apply:','a','b','d'),
     ('coupled.py:apply:','a','b','d'),('coupled.py:apply:','c','h','e'),('pathcov.py:apply:28','a','b','d'),('pathcov.py:apply:35','a','b','d'),('incidence_projection.py:build_degree:','aa','bb','h')]
first={'variance19.py':28,'coupled.py':95,'incidence_projection.py':121}; last={'coupled.py':117,'variance19.py':999,'incidence_projection.py':999}
M=Model(); n=Counter(); bad=0; cl=defaultdict(set); lines=set()
for (kind,l),_ in sorted(M.lines().items()):
    f,fn,no=l.split(':')
    for u,x,y,z in USE:
        if not (l==u or u.endswith(':') and l.startswith(u) and first[f]<=int(no)<=last[f]): continue
        for r in M.rows(kind,l): d=r.loc[z]; bad+=cap10(d)!=Q(r.loc[x],r.loc[y]); n[f]+=1; cl[f].add(tuple(sorted(d))); lines.add(l)
print('rows written with a cap',dict(n),', wrong numbers',bad,', classes',{f:len(c) for f,c in cl.items()}); print(sorted(lines,key=lambda s:(s.split(':')[0],int(s.split(':')[2])))); assert not bad
refined={}
for r in M.rows('I','d19.py:apply:48'): refined[tuple(r.loc['d'])]=Q(r.loc['k'],r.loc['l'])
print('refined slopes used',{d:str(v) for d,v in sorted(refined.items())})
for (a,b),v in sorted(refined.items()):
    # p_i <= l^2 x + m^2 y + n^2 (1-x-y) = cap/10 + (l^2-n^2)(x-2/9) + (m^2-n^2)(y-y0),  x = p_j+p_j' <= p_j+1/9,  and (m^2-n^2)(y-y0) <= 0 for (b-1)/9 <= y <= b/9
    h,x0,y0,(l,m,n_)=CAP[2,b]; assert a==2 and x0==Q(2,9) and l**2-n_**2==v>0 and h==10*(l*l*x0+m*m*y0+n_*n_*(1-x0-y0)); assert all((m*m-n_*n_)*(y-y0)<=0 for y in (Q(b-1,9),Q(b,9)))
    print((a,b),'10 p_i <=',h,'-',v,'* (10/9 - 10 p_j): proved')
