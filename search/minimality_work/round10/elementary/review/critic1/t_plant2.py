"""pair_charge 18 and 26 for the edge types that no stored graph contains (planted), and for all shapes d=h"""
from t_plant import *
M=Model(); I=M.rows('I','pair_charge.py:profile:26'); G=M.rows('G','pair_charge.py:add:18'); by={CAN[parse(r.loc['p'])]:(r,g) for r,g in zip(I,G)}; left=[k for k in sorted(pickle.load(open('pool.pkl','rb'))[2]) if k[1]]; R=Report(); rng=random.Random(8); n=0
for name in left+[k for k in by if tuple(by[k][0].loc['d'])==tuple(by[k][0].loc['h'])]:
    A=plant(name,rng,400)
    if A is None: print('no graph',name); continue
    C,F=gram(A,np.random.default_rng(n)); cfg=evalmodel.Config(C,A,F); ids={q:i for q,i in M.ids.items() if q[0:1]!=('moment',)}; vals,_,miss=evalmodel.evaluate(cfg,ids,M.reps); x=np.zeros(max(M.ids.values())+1); x[list(vals)]=list(vals.values()); x[0]=1; o=O(cfg); r,g=by[name]; ty=parse(r.loc['p']); w1=0; w2=np.zeros((2,2)); hit=0
    for kind,t0,i,j,X,Y,Z in triples(o):
        if t0!=ty: continue
        hit+=1; h=o.ip(o.S@o.g[j],o.S@o.g[i]); di,dj=1-9*o.p[i],1-9*o.p[j]; w1+=(100*di*dj-100*abs(h)**2)/600; s=10*np.sqrt(o.t[i]*o.t[j])*np.real(h); w2+=np.array([[10*o.t[i]*dj,s],[s,10*o.t[j]*di]])/600
    assert hit; R.add('pair_charge:26 '+('d=h' if tuple(r.loc['d'])==tuple(r.loc['h']) else 'd<h'),w1,M.value(r,x),100,name); R.add('pair_charge:18 '+('d=h' if tuple(r.loc['d'])==tuple(r.loc['h']) else 'd<h'),w2,M.value(g,x),10,name); n+=1
print('planted',n); R.show()
