import sys,pickle,time; sys.setrecursionlimit(10000); from single import *
from whole import problem
t=time.time(); s=problem(dimension19=True,spectra=True); d=pickle.load(open('none.pkl','rb')); assert d['ids']==s.ids
G={k:(dict(p.g[1][1]),{a:[dict(p.g[v][v]) for (i,b,m),v in p.projections.items() if i==0 and b==a] for a in (1,2)}) for k,p in s.pairs.items() if p.r}
X={k:dict(p.g[1][2]) for k,p in s.pairs.items() if p.r and p.edges}; pickle.dump(X,open('x.pkl','wb'),protocol=4)
pickle.dump(G,open('g.pkl','wb'),protocol=4); k=next(iter(G)); print(len(G),k,G[k],round(time.time()-t),'s')
