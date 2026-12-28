"""The pair types that occur in some stored graph but not in the 84 graphs of t_cover.py types: all rows that belong to them (same statements as t_plant.py).  usage: rest_types.py SECONDS PART PARTS"""
import t_plant as T; from t_plant import *; from pool import names
if __name__=='__main__':
    lim,part,parts=float(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]); t0=time.time(); M=Model(); L=index(M); pool,src,left=pickle.load(open('pool.pkl','rb')); seen=set().union(*(pickle.load(open('cover_types_%d.pkl'%k,'rb'))[1] for k in (0,1)))
    S=[names(N) for N in pool]; miss=set().union(*S)-seen; print('types in the pool',len(set().union(*S)),'compared before',len(seen),'to do',len(miss),'never in the pool',len(left)); todo=set(miss); job=[]
    while todo:
        k=max(range(len(pool)),key=lambda q:len(S[q]&todo))
        if not S[k]&todo: break
        job.append((k,sorted(S[k]&todo))); todo-=S[k]
    R=Report(); done=set(); g0,ev=T.gram,T.evalmodel; fail=0
    for n,(k,Q) in enumerate(job):
        if n%parts!=part: continue
        if time.time()-t0>lim: print('time over at graph',n,'of',len(job)); break
        A=np.array([[bool(pool[k][u]>>v&1) for v in range(30)] for u in range(30)]); C,F=g0(A,np.random.default_rng(n))
        psi=[np.abs(F[:,c].sum(1)-np.real(np.diag(F))).max() for c in C]; assert max(psi)<1e-9,'row sums'
        cfg=ev.Config(C,A,F); val=ev.evaluate(cfg,{q:i for q,i in M.ids.items() if q[0:1]!=('moment',)},M.reps); o=O(cfg); T.gram=lambda *a:(C,F); T.O=lambda c:o; T.evalmodel=type('E',(),dict(Config=staticmethod(lambda *a:cfg),evaluate=staticmethod(lambda *a:val)))
        for name in Q:
            if name in L: assert one(M,L,name,A,R,0)
            done.add(name)
    print('graphs',len(job),'types compared in this part',len(done),'%.0fs'%(time.time()-t0)); R.show(); pickle.dump(done,open('rest_%d.pkl'%part,'wb'))
