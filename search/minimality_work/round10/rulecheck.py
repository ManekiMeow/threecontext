"""Second, independent evaluation of the rule of item 12 (numpy, through the matrices themselves) on random stored graphs, and the positive controls: H33 and its 51-event refinement with their true weights must give a nonnegative value.
usage: rulecheck.py rule.txt rule_graphs.txt.gz [NUMBER]"""
import sys,os,gzip; import numpy as np; from rulepy import Rule,zvals
R=Rule(sys.argv[1]); C=[np.arange(10*x,10*x+10) for x in range(3)]; L=gzip.open(sys.argv[2],'rt').read().strip().split('\n'); rng=np.random.default_rng(1); out=[]
def cap(a,b): a,b=min(a,b),max(a,b); return .64 if a==1 else {2:1/6,3:1/13,7:.5}.get(b,1/15) if a==2 else 0.
for k in rng.permutation(len(L)):
    if len(out)>=(int(sys.argv[3]) if len(sys.argv)>3 else 200): break
    g=np.array(list(map(int,L[k].split()))).reshape(30,3); H=np.array([[(g[i][j//10]>>(j%10))&1 for j in range(30)] for i in range(30)],float); assert (H==H.T).all() and np.trace(H@H@H)==0
    s=[[int(H[i,C[y]].sum()) for y in range(3) if y!=i//10] for i in range(30)]
    if min(map(min,s))<1 or max(map(max,s))>7: continue
    M,l=R.mats(H,C); assert np.allclose(l,-l.T); z=zvals(H,C,M,l); d=np.array([cap(*x) for x in s]); v=0.
    for X in C: p=(1-d[X])/9; p[np.argmin(z[X])]-=(1-d[X].sum())/9; v+=p@z[X]
    out.append((v*30/sum((m**2).sum() for m in M),int(H.sum()/2)))
out.sort(reverse=True); print(len(out),'graphs, largest values (value, edges)',[(round(a,5),e) for a,e in out[:5]],'negative',sum(a<0 for a,_ in out))
sys.path.insert(0,os.environ['DEGREE30']); from audit_h33 import h33,refined_h33
for nm,(sz,K) in (('H33',h33()),('refined H33',refined_h33())):
    K=np.array(K,float); n=len(K); st=np.cumsum((0,)+tuple(sz)); CC=[np.arange(st[i],st[i+1]) for i in range(3)]; p=np.diag(K)/K[CC[0],CC[0]].sum(); H=((K!=0)&~np.eye(n,dtype=bool)).astype(float); M,l=R.mats(H,CC); print(nm,'value %.6f (must be >= 0)'%(p@zvals(H,CC,M,l)*30/sum((m**2).sum() for m in M)))
