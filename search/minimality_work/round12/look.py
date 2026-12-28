"""which pair types carry a stored point? usage: look.py lo hi RULE HYP SQUARES POINT.npz"""
import sys; from strong import *; import joint_screen,joint_catalog,numpy as np; from collections import defaultdict
lo,hi=int(sys.argv[1]),int(sys.argv[2]); f=eval('lambda k,d:'+sys.argv[3]); old=joint_screen.screened
joint_screen.screened=lambda a,b:joint_catalog.prune({r for r in old(a,b) if all(f(o[0],d[::-1] if o[0]==10 and o[1]==11 else d) for o,d in joint_catalog.marks(r))})
s=model(lo,hi); x=np.load(sys.argv[-1])['x']; val=lambda F:float(sum(w*x[i] for i,w in F.items() if i<len(x)))
name={0:'same',1:'other'}; T=[]
for o,v in s.views.items():
    if o==(10,11,10): continue
    for dest in (0,1):
        n=o[0]*(o[dest]-(dest==0))
        if o==(11,10,10) and dest==1: continue
        for p in v.rows(dest): T.append((n*val(p.r)/(2 if dest==0 or o[0]==o[dest] else 1)*(2 if (o[0]==10 and dest==0) else 1),o,'edge' if p.edges else name[dest],p.degree(),p.degree(1),p.counts))
tot=defaultdict(float)
for t in T: tot[t[1],t[2]]+=t[0]
print(len(s.ids),'variables; pairs per kind',{k:round(v,1) for k,v in tot.items()})
for five in (True,False):
    print('pairs with a degree five' if five else 'pairs without'); U=sorted((t for t in T if (max(t[3]+t[4])>=5)==five),reverse=True)[:14]
    for w,o,k,a,b,c in U: print('  %.2f'%w,o,k,a,b,'cells',c)
print('unordered pairs in one context by number of common neighbours')
for o,n,lab in (((10,10,11),45,('ten, towards the other ten','ten, towards the eleven')),((11,10,10),55,('eleven, towards a ten',None))):
    for j in (1,2):
        if lab[j-1] is None: continue
        c=defaultdict(float)
        for p in s.views[o].rows(0): c[p.counts[j][2]]+=n*val(p.r)
        print('  ',lab[j-1],{k:round(v,2) for k,v in sorted(c.items())})
