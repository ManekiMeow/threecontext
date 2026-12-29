"""build the strong model with a restricted list of degree pairs and store it for sol.py. usage: store.py lo hi RULE out.pkl [five|low|none [squares]]
five: at least one event has a degree >= 5, low: at least one has a degree <= 2 (multiplied by every class count and class mass); squares: the common-neighbour rows for degrees at most four between the tens.    RULE: python expression in k (size of the event's context) and d (its two degrees; for an event of a ten first towards the other ten, then towards the eleven)"""
import sys,time,pickle,resource; t0=time.time(); from strong import *; import joint_screen,joint_catalog,joint; import numpy as np
lo,hi,rule,out=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],sys.argv[4]; f=eval('lambda k,d:'+rule); old=joint_screen.screened
joint_screen.screened=lambda a,b:joint_catalog.prune({r for r in old(a,b) if all(f(o[0],d[::-1] if o[0]==10 and o[1]==11 else d) for o,d in joint_catalog.marks(r))})
s=model(lo,hi); F={}
if len(sys.argv)>6:
    import joint_squares; n0=len(s.pos); joint_squares.apply(s); s.dedup(); print('squares',len(s.pos)-n0)
if len(sys.argv)>5 and sys.argv[5]!='none':   # at least one such event in every order: multiplied by every class count and class mass, and integrality of their number
    from joint_population import rows; from unequal import total
    gram,centre=rows(s); labels=sorted({i for i,j in centre}); g5=[(i,0) for i in labels if (min(i[1])<=2 if sys.argv[5]=='low' else max(i[1])>=5)]; n0=len(s.pos)
    for m in [None]+[(i,b) for i in labels for b in (0,1)]: s.pos.append(total(gram[m,k] for k in g5)-gram[m,None])
    N=total(gram[None,k] for k in g5); NN=total(gram[j,k] for j in g5 for k in g5)
    for k in range(1,12): s.pos.append(NN-(2*k+1)*N+k*(k+1)*s.one)
    print('added',len(s.pos)-n0,'rows; labels',labels)
for k in range(3,12): F['ten',k]=2*count(s,A,lambda d:max(d)>=k); F['eleven',k]=1*count(s,C,lambda d:max(d)>=k)
for k in range(1,12): F['low ten',k]=2*count(s,A,lambda d:min(d)<=k); F['low eleven',k]=1*count(s,C,lambda d:min(d)<=k)
cls={(o,d):(2 if o==A else 1)*count(s,o,lambda e:e==d) for o in (A,C) for d in sorted({p.degree() for p in s.views[o].rows(0)})}
from joint_solve import arrays; from generate_projections import select_equations
E,P,G,sizes,diag,off=arrays(s); keep=np.sort(select_equations(s.eq)); pickle.dump(dict(E=E,P=P,G=G,sizes=sizes,diag=diag,off=off,keep=keep,n=len(s.ids),f={k:dict(v) for k,v in F.items() if v},cls={k:dict(v) for k,v in cls.items()},ids=dict(s.ids)),open(out,'wb'),4)
print(rule,len(s.ids),'variables',len(keep),'eq',P.shape[0],'ineq',len(sizes),'blocks largest',sorted(map(int,sizes))[::-1][:8],'classes',[k[1] for k in cls if k[0]==A],[k[1] for k in cls if k[0]==C],'%.0fs'%(time.time()-t0),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,'MB')
