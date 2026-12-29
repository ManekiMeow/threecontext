"""The global variables against my own traces, and the equations coupled 115,117,133,135, curvature 69, pencil 102, adjacent_mass 38: value 0, and the change of the value if one coefficient of the row is altered."""
from t_class import *
def run4(n,M,R,seed=0,cfg=None):
    cfg=cfg or cfg_of(COV[n],seed); x=M.x(cfg); o=O(cfg); P=o.P; tr=lambda *a:np.trace(np.linalg.multi_dot(a)) if len(a)>1 else np.trace(a[0]); re=np.real; ids=M.ids; six=list(permutations(range(3)))
    Q=sum(re(tr(P[a],P[b])) for a in range(3) for b in range(3) if a!=b); K=sum(re(tr(P[a],P[b],P[a],P[b])) for a in range(3) for b in range(3) if a!=b); C=sum(re(tr(P[a],P[b],P[c],P[b])) for a,b,c in six); X5=.5*sum(re(tr(P[a],P[b],P[c],P[b],P[c])) for a,b,c in six)
    for k,v in ((('four','sum','Q'),Q),(('four','sum','D'),K-Q/2+3/8),(('four','sum','C'),C),(('four','fifth'),X5)): R.add('variable %s'%(k[-1],),v/32,x[ids[k]],1,n)
    for l in ('coupled.py:apply:115','coupled.py:apply:117','coupled.py:apply:133','coupled.py:apply:135','curvature.py:apply:69','pencil.py:apply:102','adjacent_mass.py:apply:38'):
        for row in M.rows('E',l): s=M.scale(row,x); R.add('E '+l,0,M.value(row,x),max(1,s),(n,row.index)); R.r['E '+l][1]+=s>1e-6
    # adjacent_mass:38 directly: sum over y in Y of (sum of t over its neighbours in X)^2 and the mixed product
    a=o.a; t=o.t; A1=sum(t[i]*t[j]*sum(a[i,y] and a[j,y] for y in range(10*Y,10*Y+10)) for X,Y,Z in six for i in range(10*X,10*X+10) for j in range(10*X,10*X+10))/60; A2=sum(t[i]*t[j]*sum(a[i,y] and a[j,y] for y in range(10*Z,10*Z+10)) for X,Y,Z in six for i in range(10*X,10*X+10) for j in range(10*Y,10*Y+10))/60
    m2=sum(x[ids[k]] for k in ids if k[:2]==('four','mass2'))*64; mx=sum(x[ids[k]]*(1 if k[2][0]==k[2][1] else 2) for k in ids if k[:2]==('four','mass_mix'))*64; R.add('38 squares, own count',A1,m2,1,n); R.add('38 products, own count',A2,mx,1,n)
if __name__=='__main__':
    M=Model(); R=Report()
    for n in [int(v) for v in sys.argv[1:]] or [3,1,27,0,10]: run4(n,M,R,n)
    R.show()
