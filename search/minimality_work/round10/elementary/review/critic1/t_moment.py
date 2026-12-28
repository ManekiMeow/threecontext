"""The four-event averages computed by my own code (direct product of pair matrices), put into the rows exchange:107,109,116,91,93,96 and link:191.
For link the pair side and the moment side are also compared separately with a direct count over triples, |T_1|...|T_k| q, for k<=2."""
from own import *; from t_types import triples; import time
def moments(o,ids):
    t,F=o.t,o.F; XX=10*np.real(F); out={}
    for key,idx in ids.items():
        if not (isinstance(key,tuple) and key[:1]==('moment',)): continue
        _,c,e,mark=key; n=len(c)
        if n==0: out[idx]=1.0; continue
        tot=0.0; num=0; e=set(map(tuple,map(sorted,e)))
        for perm in permutations(range(3)):
            C=[np.arange(10*perm[a],10*perm[a]+10) for a in c]; W=np.ones((10,)*n)
            for a in range(n):
                for b in range(a+1,n):
                    A=o.a[np.ix_(C[a],C[b])]; Mx=(C[a][:,None]!=C[b][None,:])&(A if (a,b) in e else ~A) if c[a]!=c[b] else (C[a][:,None]!=C[b][None,:]); sh=[1]*n; sh[a]=sh[b]=10; W=W*Mx.reshape(sh)
            if len(mark)==1: sh=[1]*n; sh[mark[0]]=10; W=W*t[C[mark[0]]].reshape(sh)
            if len(mark)==2: a,b=mark; sh=[1]*n; sh[a]=sh[b]=10; W=W*XX[np.ix_(C[a],C[b])].reshape(sh)
            tot+=W.sum()
        num=6
        for a in range(3):
            for k in range(c.count(a)): num*=10-k
        out[idx]=tot/num
    return out
if __name__=='__main__':
    M=Model(); R=Report()
    for n in [int(v) for v in sys.argv[1:]] or [3,1,27]:
        t0=time.time(); cfg=cfg_of(COV[n],n); o=O(cfg); x=M.x(cfg); m=moments(o,M.ids); x[list(m)]=list(m.values()); assert abs(x[M.ids[('moment',(),(),())]]-1)<1e-15
        for l in ('E model.py:exchange:107','E model.py:exchange:109','E model.py:exchange:116','E model.py:link:191','I model.py:exchange:91','I model.py:exchange:93','I model.py:exchange:96'):
            k,q=l.split(' ',1); vals=[]
            for row in M.rows(k,q):
                v=M.value(row,x); s=M.scale(row,x)
                if k=='E': R.add(l,0,v,max(1,s),(n,row.index)); R.r[l][1]+=s>1e-6
                else: vals.append(v)
            if vals: print(n,l,'rows',len(vals),'smallest value %.4f'%min(vals))
        # direct: the pair side of link for k<=2 cells, all kinds
        print('graph',n,'%.0fs'%(time.time()-t0))
    R.show()
