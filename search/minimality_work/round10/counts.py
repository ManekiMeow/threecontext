"""Averaged model with every degree-type count fixed to one integer vector (strongest split on degree statistics)."""
import sys; from solve2 import *
U=lambda d:tuple(sorted(d))
def counts_of(E):
    from collections import Counter
    return Counter(tuple(sorted(len([w for w in E[v] if w//10==x]) for x in range(3) if x!=v//10)) for v in range(30))
def run_counts(kind,n,label,iters=120,scale=None,save=None,cuts=()):
    t0=time.time(); d=pickle.load(open(S+'single/'+kind+'.pkl','rb')); G=pickle.load(open(S+'single/g.pkl','rb')); P=d['pairs']; n={k:v for k,v in n.items() if v}; assert sum(n.values())==30
    use={k:v for k,v in P.items() if v[0] and U(v[1]) in n and U(v[2]) in n}; ids=d['ids']; inv={i:k for k,i in ids.items()}
    prof=lambda key:isinstance(key[0],tuple) and len(key[0])==3 and isinstance(key[0][0],tuple)
    present={inv[next(iter(v[0]))][0] for v in use.values()}; zero={i for k,i in ids.items() if prof(k) and k[0] not in present}
    def sub(row): return {i:c for i,c in row.items() if c and i not in zero}
    def add(o,f,c):
        for i,x in f.items(): o[i]=o.get(i,0)+c*x
    eq=list(d['eq']); types=sorted({v[1] for v in use.values()}); mean={t:{} for t in n}
    for dt in types:
        A=[(k,v) for k,v in use.items() if k[0]==(0,0) and v[1]==dt]; BC=[(k,v) for k,v in use.items() if k[0]==(0,1) and v[1] in (dt,)]; BD=[(k,v) for k,v in use.items() if k[0]==(0,1) and v[1]==dt[::-1]]
        for f in (lambda k,v:v[0], lambda k,v:G[k][0]):
            q={}; [add(q,f(k,v),1) for k,v in A]
            if f(*A[0]) is A[0][1][0]: add(mean[U(dt)],q,30)
            for t in n:
                r={}; add(r,q,n[t]-int(U(dt)==t))
                for k,v in A:
                    if U(v[2])==t: add(r,f(k,v),-9)
                for fam in (BC,BD):
                    for k,v in fam:
                        if U(v[2])==t: add(r,f(k,v),-10)
                eq.append(r)
    for t in n: r=dict(mean[t]); r[0]=r.get(0,0)-n[t]; eq.append(r)
    eq=[sub(r) for r in eq]; ch=True
    while ch:
        ch=False; new=[]
        for r in eq:
            u=[i for i in r if i]
            if len(u)==1 and not r.get(0): zero.add(u[0]); ch=True
            elif u: new.append(r)
        if ch: eq=[sub(r) for r in new]
    pos=[]; blocks=[]; seen=set()
    for r in d['pos']:
        r=sub(r)
        if any(r): pos.append(r)
    for b in d['blocks']:
        B=[[sub(x) for x in row] for row in b]; keep=[i for i in range(len(B)) if any(B[i][j] for j in range(len(B)))]
        if not keep: continue
        B=[[B[i][j] for j in keep] for i in keep]; key=str(B)
        if key not in seen: seen.add(key); (pos.append(B[0][0]) if len(B)==1 else blocks.append(B))
    for co,rhs in cuts:      # sum over profiles of co[category] * frequency <= rhs
        from coarse import cat
        r={0:float(rhs)}
        for k,v in use.items():
            for i,z in v[0].items(): r[i]=r.get(i,0)-float(co[cat(k)])*z
        pos.append(sub(r))
    keep=select_equations([{(-1 if i==0 else i):c for i,c in r.items()} for r in eq]); eq=[eq[i] for i in keep]
    print(label,kind,dict(n),'classes',len(present),'vars',len({i for r in eq+pos for i in r}),'eq',len(eq),'pos',len(pos),'blocks',len(blocks),'setup %.0fs'%(time.time()-t0),flush=True)
    r,info,x=conic(eq,pos,blocks,iters,False)
    print('   ',label,'shift %.3e'%r.x[-1],r.status,'res %.0e %.0e'%(r.r_prim,r.r_dual),'it',r.iterations,'%.0fs'%(time.time()-t0),flush=True)
    if save: pickle.dump((x,float(r.x[-1])),open(save,'wb'))
    return float(r.x[-1]),x,d,{next(iter(v[0])) for v in use.values()}
if __name__=='__main__':
    H=[]; seen=set()
    for g in json.load(open(S+'single/good.json')):
        k=(g[1],g[2],g[3],g[4])
        if g[3]<=15 and k not in seen: seen.add(k); H.append(g)
    for i in map(int,sys.argv[2].split(',')): run_counts(sys.argv[1],counts_of([set(x) for x in H[i][5]]),f'counts of graph {i}')
