import sys,pickle,time; sys.setrecursionlimit(10000); from single import *
from whole import problem
t=time.time(); kind=sys.argv[1]
kw={'none':dict(dimension19=True,spectra=True),'A':dict(dimension19=True,negative_window=(F(0),F(1))),'B':dict(dimension19=True,negative_window=(F(1),F(3,2))),'all':dict(spectra=True)}[kind]
s=problem(**kw); print(kind,len(s.ids),len(s.blocks),len(s.eq),len(s.pos),round(time.time()-t),'s')
d=dict(ids=s.ids,eq=[dict(r) for r in s.eq],pos=[dict(r) for r in s.pos],blocks=[[[dict(x) for x in row] for row in b] for b in s.blocks],pairs={k:(dict(p.r),p.degree(0) if p.r else None,p.degree(1) if p.r else None) for k,p in s.pairs.items()})
pickle.dump(d,open(f'{kind}.pkl','wb'),protocol=4)
