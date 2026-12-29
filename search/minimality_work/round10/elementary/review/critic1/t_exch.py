"""exchange 91, 93, 96: every row against the average over the pattern of 1; 10 p_k, 10(1-9p_k); 10|f_k-f_l|^2, 10|f_k+f_l|^2.  Mutation of exchange 107,109,116 and link 191: one coefficient changed by one unit."""
from t_moment import *; import random as rd
def pattern(o,c,e):
    n=len(c); e=set(map(tuple,map(sorted,e)))
    for perm in permutations(range(3)):
        C=[np.arange(10*perm[a],10*perm[a]+10) for a in c]; W=np.ones((10,)*n)
        for a in range(n):
            for b in range(a+1,n):
                A=o.a[np.ix_(C[a],C[b])]; Mx=(A if (a,b) in e else ~A) if c[a]!=c[b] else C[a][:,None]!=C[b][None,:]; sh=[1]*n; sh[a]=sh[b]=10; W=W*Mx.reshape(sh)
        yield C,W
def norm(c):
    z=6
    for a in range(3):
        for k in range(c.count(a)): z*=10-k
    return z
M=Model(); R=Report(); rnd=rd.Random(2)
for n in (3,1):
    cfg=cfg_of(COV[n],n); o=O(cfg); x=M.x(cfg); m=moments(o,M.ids); x[list(m)]=list(m.values()); D=np.array([[10*np.real(o.ip(o.f[i]-o.f[j],o.f[i]-o.f[j])) for j in range(30)] for i in range(30)]); S=np.array([[10*np.real(o.ip(o.f[i]+o.f[j],o.f[i]+o.f[j])) for j in range(30)] for i in range(30)])
    for l in (91,93,96):
        cnt=Counter()
        for row in M.rows('I','model.py:exchange:%d'%l):
            c,e=tuple(row.loc['c']),tuple(map(tuple,row.loc['edges'])); k=cnt[c,e]; cnt[c,e]+=1; tot=0; nn=len(c)
            for C,W in pattern(o,c,e):
                if l==91: tot+=W.sum()
                elif l==93: a=k//2; sh=[1]*nn; sh[a]=10; w=o.t[C[a]]; tot+=(W*(w if k%2==0 else 10-9*w).reshape(sh)).sum()
                else: a,b=e[k//2]; sh=[1]*nn; sh[a]=sh[b]=10; tot+=(W*(D if k%2==0 else S)[np.ix_(C[a],C[b])].reshape(sh)).sum()
            R.add('I exchange:%d'%l,tot/norm(c),M.value(row,x),1,(n,c,e,k))
        print(n,l,'patterns',len(cnt),'rows',sum(cnt.values()))
    for l in ('model.py:exchange:107','model.py:exchange:109','model.py:exchange:116','model.py:link:191'):
        hit=0; rows=M.rows('E',l)
        for _ in range(40):
            row=rnd.choice(rows); f=dict(row.form); i=rnd.choice([q for q in f if abs(x[q])>1e-9]); f[i]+=1; hit+=abs(M.value(row._replace(form=f),x))>1e-9*max(1,M.scale(row,x))
        print('mutations of',l,'reported',hit,'of 40')
R.show()
