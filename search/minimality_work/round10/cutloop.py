"""Cutting planes on one count vector: solve, separate the relaxed point from genuine graphs by common-neighbour statistics, repeat.
The right-hand sides come from a local search over graphs, so the cuts are conjectural."""
import sys; from coarse import *; import counts as CT
def separate(R,pool,F,secs,rounds,rnd,verbose=False):
    D=1/np.sqrt(R+.004)
    for it in range(rounds):
        A=np.array(F).T*D[:,None]; sol,_=nnls(np.vstack([A,1e3*np.ones(len(F))]),np.append(D*R,1e3)); m=np.array(F).T@sol; c=D*D*(R-m); V=np.array(F)@c
        k=int(np.argmax(V)) if rnd.random()<.6 else rnd.choice(list(np.flatnonzero(sol>1e-9))); (v,g),n=anneal(lambda h:float(coarse_graph(h)@c),pool[k],secs,rnd,.05*abs(c@R-V.max())+1e-4); pool.append(g); F.append(coarse_graph(g))
    A=np.array(F).T*D[:,None]; sol,_=nnls(np.vstack([A,1e3*np.ones(len(F))]),np.append(D*R,1e3)); m=np.array(F).T@sol; c=D*D*(R-m); return c/abs(c).max(),m,float((np.array(F)@c).max()/abs(c).max()),float(c@R/abs(c).max())
if __name__=='__main__':
    kind,tag,seed,rounds=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]); n={tuple(map(int,k.split(','))):int(v) for k,v in (x.split(':') for x in sys.argv[5].split('/'))}
    rnd=random.Random(seed); pool=[Gr([set(x) for x in g[5]]) for g in json.load(open('good.json'))]; F=[coarse_graph(g) for g in pool]; cuts=[]
    for it in range(rounds):
        eps,x,d,cl=CT.run_counts(kind,n,f'{tag} round {it}',cuts=cuts); R=coarse_point(d,{i:x.get(i,0.) for i in cl})
        t=time.time(); c,m,best,need=separate(R,pool,F,5,9,rnd); cuts.append((c,best+.02*abs(need-best))); nm={v:k for k,v in CO.items()}; nm[EDGE]='edge'
        print(f'   {tag} cut {it}: relaxed {need:.4f} > best graph {best:.4f} ({time.time()-t:.0f}s); (1,1) share {R[CO["s",1,1]]:.3f} vs {m[CO["s",1,1]]:.3f};',[(nm[i],round(c[i],2)) for i in np.argsort(-abs(c))[:7]],flush=True)
        pickle.dump((cuts,[g.key() for g in pool],eps),open(f'cuts_{tag}.pkl','wb'))
