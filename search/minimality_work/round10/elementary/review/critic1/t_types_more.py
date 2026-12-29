from t_types import *
import time
t0=time.time(); M=Model(); R=Report(); T=set(); combo=Counter(); lab={}
rows={l:M.rows(*l) for l in (('I','curvature.py:apply:49'),('I','coupled.py:apply:112'),('I','coupled.py:apply:114'),('G','curvature.py:apply:62'),('G','coupled.py:apply:108'))}
for l,R0 in rows.items():
    for r in R0: lab.setdefault((l[1],parse(r.loc['p'])),(r.loc.get('flip'),r.loc.get('selfdual'),bool(r.loc.get('n')),bool(r.loc.get('m')),r.loc.get('dest',0)))
for n in map(int,sys.argv[1].split(',')):
    acc=run(n,M,R,n+int(sys.argv[2])); T|=set(acc)
    for (l,ty),v in lab.items():
        if ty in acc: combo[(l,)+v]+=1
    if time.time()-t0>95: print('stopped after graph',n); break
print('oriented types met',len(T),'%.0fs'%(time.time()-t0)); R.show()
print('rows with a nonzero value by (line, exchanged name, self-dual, common neighbours in Y, in Z, kind)'); tot=Counter((l,)+v for (l,ty),v in lab.items())
for k in sorted(tot,key=str): print(k,'rows',tot[k],'met',combo[k])
