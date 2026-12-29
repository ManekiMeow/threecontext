"""Restart of the column generation over mixtures of genuine graphs."""
import sys; from cg import *
kind,tag,rounds,seed=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]); d=pickle.load(open(kind+'.pkl','rb')); P=d['pairs']; rnd=random.Random(seed)
def from_key(k): g=Gr.__new__(Gr); g.n=[list(r) for r in k]; return g
keys,w,_=pickle.load(open('cg_m.pkl','rb')); base=[from_key(k) for k in keys]; act=[g for g,v in zip(base,w) if v>1e-4]; rest=[g for g,v in zip(base,w) if v<=1e-4]; act+=rnd.sample(rest,14)
keys2,w2,_=pickle.load(open('cg_s.pkl','rb')); act+=[from_key(k) for k,v in zip(keys2,w2) if v>.01][:3]; print('start',len(act),flush=True)
for it in range(rounds):
    t=time.time(); cols=[classes(P,g) for g in act]; r,w,price,zs,size=master(d,cols)
    print(f'round {it} graphs {len(act)} size {size} shift {r.x[-1]:.3e} {r.status} res {r.r_prim:.0e} {r.r_dual:.0e} it {r.iterations} {time.time()-t:.0f}s weights',[(round(v,3),act[k].low()) for k,v in enumerate(w) if v>.02],flush=True)
    pickle.dump(([g.key() for g in act],list(map(float,w)),float(r.x[-1]),price,zs),open(f'cg2_{tag}.pkl','wb'))
    found,steps=search(P,price,zs,[g for g,v in zip(act,w) if v>1e-3] or act,70,seed+it,maxnew=[6,2,12,0][it%4])
    print('   search',steps,'steps, best scores',[(round(float(a),6),b,h.low()) for a,b,h in found[:6]],flush=True)
    keep=[g for g,v in zip(act,w) if v>1e-4]+[g for g,v in zip(act,w) if v<=1e-4 and rnd.random()<.35]; add=[]
    for a,b,h in found:
        if len(add)<14 and all(sum((x^y).bit_count() for r1,r2 in zip(h.n,q.n) for x,y in zip(r1,r2))>12 for q in add): add.append(h)
    act=keep+add
