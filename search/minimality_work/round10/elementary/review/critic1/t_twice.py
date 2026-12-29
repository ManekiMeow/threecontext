"""twice_split:29: the block is the averaged Gram matrix 10 E_d Re<a|b> of nine vectors of the root and the sums of f_j over groups of partners.
My own vector lists; the order of the group columns is recovered by matching columns (every stored column must be used exactly once)."""
from own import *
def lists(o,r):
    s=lambda S:sum((o.f[y] for y in S),np.zeros(30,complex)); PY,PZ=o.P[r.Y],o.P[r.Z]; f=o.f[r.i]; SB,SC=s(r.NY),s(r.NZ); return [f,SB,SC,PY@f,PZ@f,PZ@SB,PY@SC,PZ@(PY@f),PY@(PZ@f)]
def run(n,M,R,seed=0,mut=None,only=None,cfg=None):
    cfg=cfg or cfg_of(COV[n],seed); x=M.x(cfg); o=O(cfg); T=defaultdict(lambda:np.zeros((9,9))); V=defaultdict(lambda:defaultdict(lambda:np.zeros(10)))
    for r in o.roots():
        L=lists(o,r); T[r.d]+=10/60*np.array([[np.real(o.ip(a,b)) for b in L] for a in L]); com=lambda j,S:sum(bool(o.a[j,y]) for y in S)
        for W,kind in ((r.X,'X'),(r.Y,'Y'),(r.Z,'Z')):
            G=defaultdict(list)
            for j in range(10*W,10*W+10):
                if j==r.i: G['i'].append(j)
                elif kind=='X': G[min(2 if mut!='cap' else 1,com(j,r.NY)),min(2,com(j,r.NZ)),o.d(j,r.Y,r.Z)].append(j)
                else: G[bool(o.a[r.i,j]),com(j,r.NZ if kind=='Y' else r.NY)].append(j)
            for k,S in G.items(): sj=sum(o.f[y] for y in S); V[r.d,kind][k]+=10/60*np.array([np.real(o.ip(a,sj)) for a in L]+[np.real(o.ip(sj,sj))])
    # stored rows per class in the order: first block, then Y, then (d not symmetric) Z
    seq=defaultdict(list)
    for row in M.rows('G','twice_split:arrow:29'): seq[tuple(row.loc['d'])].append(row)
    for d,rows in seq.items():
        kinds=['X','Y']+(['Z'] if d[0]!=d[1] else []); assert len(rows)==len(kinds),(d,len(rows))
        for kind,row in zip(kinds,rows):
            lab=dict(X=list(range(9)),Y=[0,1,2,3,4,5,6,8],Z=[0,2,1,4,3,6,5,7])[kind]; W=M.value(row,x); q=len(lab); R.add('29 leading part '+kind,T[d][np.ix_(lab,lab)],W[:q,:q],1,(n,d,kind)); m=len(W)-q; D=W[q:,q:]; assert abs(D-np.diag(np.diag(D))).max()<1e-12 and abs(W[:q,q:]-W[q:,:q].T).max()<1e-12
            stored=[tuple(W[:q,q+k])+(D[k,k],) for k in range(m)]; mine=[tuple(v[lab])+(v[9],) for v in V[d,kind].values()]; stored=[s for s in stored if max(map(abs,s))>1e-11]; mine=[s for s in mine if max(map(abs,s))>1e-11]; ok=len(stored)==len(mine); dev=0.0
            if ok:
                left=list(stored)
                for v in mine: k=min(range(len(left)),key=lambda k:max(abs(a-b) for a,b in zip(left[k],v))); dev=max(dev,max(abs(a-b) for a,b in zip(left.pop(k),v)))
            R.add('29 group columns '+kind,0 if ok and not mine else 1,1+dev if ok and mine else (0 if ok else 9),1,(n,d,kind,len(stored),len(mine)))
if __name__=='__main__':
    M=Model(); R=Report()
    for n in [3,0,1,27,39]: run(n,M,R,n)
    R.show(); Q=Report(); run(3,M,Q,0,'cap'); print('mutation: groups by min(1,common in Y)'); Q.show()
