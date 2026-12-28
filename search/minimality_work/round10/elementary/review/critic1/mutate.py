"""power of the tests: change ONE coefficient of ONE row of a line by one unit (a variable that is not zero in the graph) and see whether the comparison reports it.  usage: mutate.py class|types|base"""
from own import *; import time,t_class,t_eq,t_twice,t_pair,t_types,t_base; from cover0 import P
import random as rd
what=sys.argv[1]; n=3; M=Model(); cfg=cfg_of(COV[n],7); x=M.x(cfg); rnd=rd.Random(4); orig=M.rows; t0=time.time()
T=('d19.py:apply:43','d19.py:apply:48','d19.py:apply:51','d19.py:apply:52','coupled.py:apply:96','coupled.py:apply:108','coupled.py:apply:110','coupled.py:apply:112','coupled.py:apply:114','curvature.py:apply:46','curvature.py:apply:47','curvature.py:apply:49','curvature.py:apply:62')
L=[(part,)+tuple(l.split(' ',1)) for part,t in P.items() for l in t.split('\n')]; sel=[(p,k,l) for p,k,l in L if ('base' if p=='base' and 'twice' not in l else 'types' if l in T else 'class')==what and 'exchange' not in l and 'link' not in l]
run={'class':[t_class.run2,t_eq.run4,t_twice.run,t_pair.run],'types':[t_types.run],'base':[t_base.run3]}[what]; which={'curvature.py:apply:69':[t_eq.run4],'coupled.py:apply:115':[t_eq.run4],'coupled.py:apply:117':[t_eq.run4],'coupled.py:apply:133':[t_eq.run4],'coupled.py:apply:135':[t_eq.run4],'pencil.py:apply:102':[t_eq.run4],'adjacent_mass.py:apply:38':[t_eq.run4],'twice_split:arrow:29':[t_twice.run],'pair_charge.py:add:18':[t_pair.run],'pair_charge.py:grouped:50':[t_pair.run],'pair_charge.py:profile:26':[t_pair.run]}
ok=0; missed=[]
for p,k,l in sel:
    rows=orig(k,l); cand=[(a,(r,c),i) for a,row in enumerate(rows) for (r,c,e) in ([(r,c,e) for r,u in enumerate(row.form) for c,e in enumerate(u) if c<=r] if k=='G' else [(0,0,row.form)]) for i in e if abs(x[i])>1e-9]; a,(r,c),i=rnd.choice(cand); row=rows[a]
    if k=='G': f=[[dict(e) for e in u] for u in row.form]; f[r][c][i]+=1; (f[c][r].__setitem__(i,f[c][r].get(i,0)+1) if r!=c else None)
    else: f=dict(row.form); f[i]+=1
    new=rows[:a]+[row._replace(form=f)]+rows[a+1:]; M.rows=lambda kk,ll,k=k,l=l,new=new:new if (kk,ll)==(k,l) else orig(kk,ll); R=Report()
    try:
        for g in which.get(l,run[:1] if what=='class' else run): g(n,M,R,cfg=cfg)
        hit=len(R.bad)>0
    except AssertionError: hit=True
    M.rows=orig; ok+=hit
    if not hit: missed.append((k,l,M.inv[i],float(x[i])))
print(what,'lines',len(sel),'mutation reported',ok,'missed',missed,'%.0fs'%(time.time()-t0))
