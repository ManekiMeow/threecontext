"""pair_charge 18 and 26: edge types that were neither in the graphs of t_cover.py class nor planted by t_plant2.py"""
import t_plant as T; from t_plant import *; from pool import names
M=Model(); I=M.rows('I','pair_charge.py:profile:26'); G=M.rows('G','pair_charge.py:add:18'); by={CAN[parse(r.loc['p'])]:(r,g) for r,g in zip(I,G)}; assert len(I)==len(G)==len(by)      # same loop in the code, the numbers below test the pairing
pool,src,left=pickle.load(open('pool.pkl','rb'))
seen=set().union(*(pickle.load(open('cover_class_%d.pkl'%k,'rb'))[1] for k in (0,1,2))); same_=[k for k in by if tuple(by[k][0].loc['d'])==tuple(by[k][0].loc['h'])]; todo=set(by)-seen-set(left)-set(same_); print('edge types',len(by),'in the class runs',len(set(by)&seen),'planted',len(set(by)&(set(left)|set(same_))),'to do',len(todo))
S=[names(N)&todo for N in pool]; R=Report(); t0=time.time()
while todo:
    k=max(range(len(pool)),key=lambda q:len(S[q]&todo)); Q=S[k]&todo
    if not Q: print('not found',todo); break
    todo-=Q; A=np.array([[bool(pool[k][u]>>v&1) for v in range(30)] for u in range(30)]); C,F=gram(A,np.random.default_rng(k)); cfg=evalmodel.Config(C,A,F); vals=evalmodel.evaluate(cfg,{q:i for q,i in M.ids.items() if q[0:1]!=('moment',)},M.reps)[0]; x=np.zeros(max(M.ids.values())+1); x[list(vals)]=list(vals.values()); x[0]=1; o=O(cfg); want={parse(by[q][0].loc['p']):[0,np.zeros((2,2)),0,q] for q in Q}
    for kind,ty,i,j,X,Y,Z in triples(o):
        if ty not in want: continue
        h=o.ip(o.S@o.g[j],o.S@o.g[i]); di,dj=1-9*o.p[i],1-9*o.p[j]; s=10*np.sqrt(o.t[i]*o.t[j])*np.real(h); w=want[ty]; w[0]+=(100*di*dj-100*abs(h)**2)/600; w[1]=w[1]+np.array([[10*o.t[i]*dj,s],[s,10*o.t[j]*di]])/600; w[2]+=1
    for ty,(a,b,n,q) in want.items(): assert n; R.add('pair_charge:26',a,M.value(by[q][0],x),100,q); R.add('pair_charge:18',b,M.value(by[q][1],x),10,q)
    if time.time()-t0>95: print('time'); break
print('%.0fs'%(time.time()-t0)); R.show()
