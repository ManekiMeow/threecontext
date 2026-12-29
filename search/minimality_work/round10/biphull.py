"""Are the one-sided statistics (degrees and common neighbours within one pair of contexts) of a relaxed point a mixture of 10x10 bipartite graphs?"""
import sys,subprocess,time; from hull import *; from scipy.optimize import linprog; bc=int.bit_count; U=lambda *t:tuple(sorted(t))
def onesided(P,val):
    y=defaultdict(float)
    for (c,e,n),v in P.items():
        r=val(v[0])
        if not r: continue
        d0,d1=v[1],v[2]
        if c==(0,0):
            for s in (0,1): y[('s',)+U(d0[s],d1[s])+(n[1+s][2],)]+=45*r
        else: y[('e' if e else 'n',)+U(d0[0],d1[0])+(0,)]+=100*r
    return y
def bstat(rows):
    y=defaultdict(float); cols=[sum((rows[i]>>j&1)<<i for i in range(10)) for j in range(10)]
    for M in (rows,cols):
        for i in range(10):
            for j in range(i): y[('s',)+U(bc(M[i]),bc(M[j]))+(bc(M[i]&M[j]),)]+=1
    for i in range(10):
        for j in range(10): y[('e' if rows[i]>>j&1 else 'n',)+U(bc(rows[i]),bc(cols[j]))+(0,)]+=1
    return y
if __name__=='__main__':
    b,secs,rounds,seed=sys.argv[1],float(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]); d,r=target_full(S+f'runs/d19_{b}.npz',b); y=onesided(d['pairs'],lambda f:sum(c*max(r.get(i,0),0) for i,c in f.items()))
    print(b,'edges',sum(x for k,x in y.items() if k[0]=='e'),'degrees',{q:round(sum(x*((k[1]==q)+(k[2]==q)) for k,x in y.items() if k[0] in 'en')/10,2) for q in range(1,8)},'side counts',{q:round(sum(x for k,x in y.items() if k[0]=='s' and k[3]==q),2) for q in range(5)}); pool=[]; F=[]; f={}
    keys=set(y)
    for it in range(rounds):
        with open(f'bip_{b}{seed}.txt','w') as o:
            for p in range(1,8):
                for q in range(p,8):
                    for m in range(8): o.write('s %d %d %d %.12g\n'%(p,q,m,f.get(('s',p,q,m),-.2 if f else 0)))
                    for t in 'en': o.write('%s %d %d 0 %.12g\n'%(t,p,q,f.get((t,p,q,0),-.2 if f else (.01 if t=='e' else 0))))
        ps=[subprocess.Popen(['./bip',f'bip_{b}{seed}.txt',str(seed*1000+10*it+j),str(secs),'60','1'],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,text=True) for j in range(1)]; new=0; top=-1e9
        for p in ps:
            for l in p.communicate()[0].splitlines():
                x=l.split(); top=max(top,float(x[0])); k=tuple(map(int,x[1:]))
                if k not in pool: pool.append(k); F.append(bstat(k)); new+=1; keys|=set(F[-1])
        # nearest point of the hull in scaled coordinates
        K=sorted(keys); D=np.array([1/np.sqrt(y.get(k,0)+.05) for k in K]); Y=np.array([y.get(k,0.) for k in K]); A=np.array([[g.get(k,0.) for k in K] for g in F]).T; sol,_=nnls(np.vstack([A*D[:,None],1e3*np.ones(len(F))]),np.append(D*Y,1e3),maxiter=20000); m=A@sol; cc=D*D*(Y-m); dist=float(np.linalg.norm(D*(Y-m))); f={k:cc[i]/dist for i,k in enumerate(K)}; gap=float((cc@Y-(A.T@cc).max())/dist); n=len(K); act=[(round(float(w),3),sum(bc(q) for q in pool[g])) for g,w in enumerate(sol) if w>.02]
        if it%5==4 or it==rounds-1 or gap<1e-7: print(f'{b} round {it} pool {len(pool)} statistics {n} previous best graph {top:.4f} distance {dist:.5f} gap {gap:.5f} weights {act[:8]}',[(k,round(f[k],2)) for k in sorted(K,key=lambda k:-abs(f[k]*(y.get(k,0)+.3)))[:10]] if it==rounds-1 else '',flush=True)
        if dist<1e-5: break
    pickle.dump((pool,f,gap),open(f'biphull_{b}.pkl','wb'))
