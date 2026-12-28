"""rows and (row, type) pairs without a nonzero value in check_types.py: which are zero by themselves, and a further pass for the others.  usage: leftovers.py SECONDS SEED OUT.pkl IN.pkl ..."""
import sys; _A=sys.argv[1:]; sys.argv=[sys.argv[0],'none']
from check_types2 import *
T,seed=float(_A[0]),int(_A[1]); S={}
for fn in _A[3:]:
    for l,w in pickle.load(open(fn,'rb'))[2].items(): S.setdefault(l,set()).update(w['tested'])
index(); l=('I','model.py:profile:156'); R=M.rows(*l); un=[r for k,r in enumerate(R) if k not in S[l]]; print(l[1],'not tested',len(un),'all with an empty rest of the context:',all(r.loc['left']==0 for r in un),'rows with an empty rest',sum(r.loc['left']==0 for r in R))
l=('E','projections.py:through_cell:267'); tab=table(l); P={(int(a),TNAME[b]) for a,b in zip(tab.I,tab.t) if b<len(TNAME)-1}-S[l]; ok=0
for k,t in P:
    r=tab.rows[k]; h=component(r); d=r.loc['d'] if r.loc['a']==1 else r.loc['d'][::-1]
    # adjacent pairs (i,z), z the partner in the second context, whose event z has i as its only neighbour in A
    ok+=t[1]!=() and r.loc['dest']==0 and r.loc['mask']==3 and h in (5,6) and any(degree(u,0)==d and degree(u,1)[0]==1 and E.rep[u][0]==t for u in E.types if u[1])
print(l[1],'not tested',len(P),'zero because i is the only neighbour of z in A:',ok); REST=set(P); WANT=set(P)
for k,t in sorted(P):
    r=tab.rows[k]; h=component(r); d=r.loc['d'] if r.loc['a']==1 else r.loc['d'][::-1]
    if not (t[1]!=() and r.loc['dest']==0 and r.loc['mask']==3 and h in (5,6) and any(degree(u,0)==d and degree(u,1)[0]==1 and E.rep[u][0]==t for u in E.types if u[1])): print('   ',{q:r.loc[q] for q in ('d','dest','a','mask')},'component',h,t)
    else: WANT.discard((k,t))
l67=l
l=('E','model.py:link:191'); tab=table(l); L={(int(a),TNAME[b]) for a,b in zip(tab.I,tab.t) if b<len(TNAME)-1}-S[l]; l2=('E','projections.py:identify:104'); R2=M.rows(*l2); K={k for k in range(len(R2)) if k not in S[l2]}; nm=lambda k:(R2[k].loc['c'],R2[k].loc['edges'],R2[k].loc['counts'])
print(l[1],'not tested',len(L),' ',l2[1],'not tested',len(K)); rng=random.Random(seed); STAT.clear(); need={t for _,t in L|WANT}|{nm(k) for k in K}; print('types',len(need)); q=0
while need and time.time()-T0<T:
    t=rng.choice(sorted(need)); g=(build if q%2 else build2)(t,rng); q+=1
    if g is None: continue
    one_graph(g[0],g[1],need); L-=STAT.get(l,dict(tested=set()))['tested']; K-=STAT.get(l2,dict(tested=set()))['tested']; WANT-=STAT.get(l67,dict(tested=set()))['tested']; need={t for _,t in L|WANT}|{nm(k) for k in K}
print('further graphs',q,'left: link',len(L),sorted(L)[:3],'identify',len(K),'through_cell:267',len(WANT),'failures',sum(len(s['fail']) for s in STAT.values()),'%.0fs'%(time.time()-T0))
for k,t in sorted(L)[:6]: print(tab.rows[k].loc['indices'],tab.rows[k].loc['terms'],tab.rows[k].loc['d'],tab.rows[k].loc['e'],t)
pickle.dump((set(),[],STAT,q),open(_A[2],'wb'))
