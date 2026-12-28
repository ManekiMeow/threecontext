"""Direct evaluation of the witnesses of REPORT.md from cfg.F, cfg.p, cfg.adj, cfg.P, compared with M.value(row,x) for every row of the thirteen lines,
and of the own description entry(q,u,v) of the variables, compared with x.
E[..] = (1/60) sum over the six orders (A,B,C) and i in A.
usage: python3 witness.py CONFIG ...   CONFIG = s:SEED (random), l:SEED (with a leaf), n:SEED (without), f:K (graphs2.txt), g:K (graphs.txt), p:FILE:K (own planted graphs)"""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *
import own,time; from collections import defaultdict,Counter; from own import entry,freq,numbers,degrees,flip,swap; from itertools import permutations; from math import comb
from caps import CAP
LINES=[('E','elem.py:counts:99'),('E','elem.py:counts:100'),('I','elem.py:build:93'),('I','elem.py:counts:102'),('I','elem.py:counts:103'),('I','elem.py:problem:110'),('I','elem.py:profile:75'),('I','elem.py:profile:81'),('I','elem.py:profile:84'),('I','elem.py:profile:87'),('G','marginals.py:capacity:83'),('I','marginals.py:capacity:82'),('E','fan.py:apply:127')]
def names_of(cfg):
    """name of every ordered pair in every order of the contexts, with the classes of the other events"""
    a=cfg.adj
    for perm in permutations(range(3)):
        D=[cfg.ctx[c] for c in perm]
        for i in D[0]:
            for t in (0,1):
                for j in D[t]:
                    if j==i: continue
                    cl={}
                    for X in range(3):
                        for y in D[X]:
                            if y in(i,j): continue
                            m=int(a[i,y])+2*int(a[j,y])
                            if m: cl.setdefault((X,m),[]).append(y)
                    n=tuple(tuple(len(cl.get((X,m),())) for m in (1,2,3)) for X in range(3))
                    yield perm,D,i,j,t,((0,t),((0,1),) if a[i,j] else (),n),cl
def vectors(cfg,i,j,q,cl):
    """coefficient vectors of psi, f_i, f_j, class sums, projections"""
    I=cfg.I; F,p=cfg.F,cfg.p; v={'psi':cfg.psi,'i':I[i],'j':I[j]}
    for (X,m),L in cl.items():
        v['S',X,m]=I[L].sum(0)
        if X in (0,q[0][1]): continue
        for s,k,b in (('i',i,1),('j',j,2)):
            if m&b:
                o=np.zeros(cfg.n,complex)
                for y in L: o[y]=F[y,k]/p[y]                    # g_y <g_y|f_k>
                v['P',s,X,m]=o
    return v
def direct(cfg):
    """values of the witnesses, keyed like the rows"""
    a,F,p,I,P=cfg.adj,cfg.F,cfg.p,cfg.I,cfg.P; R=np.real; out=defaultdict(float); ip=lambda u,v:R(cfg.ip(u,v)); one=set()
    deg=lambda i,X:int(a[i,X].sum()); own_ctx={i:c for c in range(3) for i in cfg.ctx[c]}
    lf={i for i in range(30) if min(deg(i,cfg.ctx[c]) for c in range(3) if c!=own_ctx[i])==1}
    for perm in permutations(range(3)):
        A,B,C=[cfg.ctx[c] for c in perm]; PC=P[perm[2]]; w0=1/60
        dA={y:deg(y,A) for y in B+C}; dB={y:deg(y,B) for y in A+C}; dC={y:deg(y,C) for y in A+B}
        for i in A:
            d=(dB[i],dC[i]); one.add(d); NB=[y for y in B if a[i,y]]; NC=[y for y in C if a[i,y]]
            for k,w in enumerate((1,10*p[i])):
                out['99s',d,k]+=w0*w*sum(dB[j] for j in A); out['99c',d,k]+=-w0*w*sum(dA[y] for y in B)
                out['100p',d,k]+=w0*w/10*sum(dC[y] for y in B); out['100m',d,k]+=-w0*w/10*sum(dB[y] for y in C)
                out['102',d,k]+=w0*w*(1-sum(j in lf for j in A if j!=i)); out['103',d,k,0]+=w0*w*(1-sum(j in lf for j in B)); out['103',d,k,1]+=w0*w*(1-sum(j in lf for j in C))
            far=[j for j in A if j!=i and not (a[i]&a[j]).any()]; out['93',d]+=10*w0*(1-9*p[i]-p[far].sum())
            out['110']+=w0*30*(i in lf)
            # triples i,z,j
            fi=I[i]
            for t,J in ((0,[j for j in A if j!=i]),(1,C)):
                for z in NB:
                    Dz=dC[z] if t==0 else dA[z]
                    vals=np.array([1,10*p[i],10*p[z],10*R(F[i,z]),10*abs(F[z,i])**2/p[z]])
                    for j in J:
                        if not a[z,j]: continue
                        cap=10-sum(bool(a[i,y] or a[j,y]) for y in C) if t==0 else 10-dA[j]; assert Dz<=cap
                        for b in range(Dz,cap): out['cap',d,t,b]=out['cap',d,t,b]+w0*vals
            # contractions
            bi,ci,qi=(I[NB].sum(0),I[NC].sum(0),PC@fi)
            sB=sum(I[[y for y in B if a[j,y]]].sum(0) for j in A if j!=i); sA=sum(I[[j for j in A if a[j,y]]].sum(0) for y in B); sC=sum(I[[z for z in C if a[z,y]]].sum(0) for y in B)
            for k,Zv in ((1,ci),(2,qi)): out['fan1',d,k,'s']+=10*w0*ip(Zv,sB); out['fan1',d,k,'c']+=-10*w0*ip(Zv,sum(dA[y]*I[y] for y in B))
            for k,Zv in ((0,bi),(1,ci),(2,qi)): out['fan2',d,k,'c']+=10*w0*ip(Zv,sA); out['fan2',d,k,'s']+=-10*w0*ip(Zv,sum(dB[j]*I[j] for j in A))
            out['fan3',d,'p']+=w0*ip(bi,sC); out['fan3',d,'m']+=-w0*ip(bi,sum(dB[z]*I[z] for z in C))
            out['fan4',d,'p']+=10*w0*ip(bi,sum(PC@I[y] for y in B)); out['fan4',d,'m']+=-10*w0*ip(bi,cfg.psi)
    out['110']-=1
    pair=defaultdict(float)
    for perm,D,i,j,t,q,cl in names_of(cfg):
        N=1/(60*(9+t)); pair[q,'r']+=N; d,e=degrees(q); pi,pj=p[i],p[j]
        if t==0:
            for (X,Y) in ((1,2),(2,1)):
                L=cl.get((X,3)); u=10-sum(q[2][Y])
                if L and u<8:
                    low=[y for y in L if a[y,D[Y]].sum()<=2]; need=len(L)-sum(comb(u,k) for k in range(3,u+1))
                    if need>0: assert len(low)>=need; pair['81',q,X]+=N*10*(15*sum(1-9*p[y] for y in L)-need) if u!=1 else N*10*(25*sum(1-9*p[y] for y in L)-16)
            pair['75',q]+=N*(16-90*(pi+pj))
        elif q[1]:
            for s,u,px,py in (('i',d,pi,pj),('j',e,pj,pi)):
                if u[0]==1: pair['84',q,s,0]+=N*(10-40*px-90*py); pair['84',q,s,1]+=N*(128-1250*px-990*py)
        for s,u,px in (('i',d,pi),('j',e,pj)):
            v=CAP[tuple(sorted(u))]
            if v is not None: pair['87',q,s]+=N*(v.numerator-v.denominator*10*px)
    return out,pair,one,lf
def main(args):
    M=Model(); ROW={kl:M.rows(*kl) for kl in LINES}; hit={kl:np.zeros(len(ROW[kl]),bool) for kl in LINES}; dev=Counter(); worst=0; seen=set(); nz=Counter(); done=0
    for arg in args:
        k,_,s=arg.partition(':'); t0=time.time()
        if k=='p': f,_,s=s.partition(':'); cfg=wide(planted(f,int(s)),int(s))
        else:
            try: cfg=config(int(s),leaf={'l':True,'n':False}.get(k),file={'f':'graphs2.txt','g':'graphs.txt'}.get(k))
            except ValueError: print(arg,'no graph for this seed',flush=True); continue
        done+=1
        x=M.x(cfg); out,pair,one,lf=direct(cfg)
        # the variables themselves
        G={}; cnt=Counter()
        for perm,D,i,j,t,q,cl in names_of(cfg):
            v=vectors(cfg,i,j,q,cl); K=sorted(v,key=str); V=np.array([v[u] for u in K]); g=10*np.real(V.conj()@cfg.F@V.T)/(60*(9+t))
            if q in G: G[q][1]+=g
            else: G[q]=[K,g]
            cnt[q]+=1/(60*(9+t))
        dv=0
        for q,(K,g) in G.items():
            assert abs(sum(c*x[a] for a,c in freq(q).items())-cnt[q])<1e-12; seen.add(own.IDS[own.MAP[q][0],'r'])
            for r,u in enumerate(K):
                for c,w in enumerate(K): dv=max(dv,abs(g[r,c]-sum(m*x[a] for a,m in entry(q,u,w).items())))
        def check(kl,n,row,val,parts=()):
            nonlocal worst
            y=M.value(row,x); sc=M.scale(row,x); e=np.abs(np.asarray(y)-np.asarray(val)).max(); worst=max(worst,e/(1+sc))
            if sc>1e-10: hit[kl][n]=True; nz[kl]+=1
            if e>1e-9*(1+sc): dev[kl]+=1
        split=lambda row,t:sum(c*x[a] for a,c in row.form.items() if M.inv[a][0][0]==(0,t))
        for kl in LINES:
            for n,row in enumerate(ROW[kl]):
                l=kl[1]; L=row.loc
                if l.endswith('counts:99'):
                    d=L['d']; k=n%2; check(kl,n,row,0); assert abs(split(row,0)-out['99s',d,k])<1e-8 and abs(split(row,1)-out['99c',d,k])<1e-8
                elif l.endswith('counts:100'): d=L['d']; check(kl,n,row,out['100p',d,n%2]+out['100m',d,n%2])
                elif l.endswith('build:93'): check(kl,n,row,out['93',L['d']])
                elif l.endswith('counts:102'): check(kl,n,row,out['102',L['d'],n%2])
                elif l.endswith('counts:103'): check(kl,n,row,out['103',L['d'],n//2%2,n%2])
                elif l.endswith('problem:110'): check(kl,n,row,out['110'])
                elif ':profile:' in l:
                    q=next(M.inv[a][0] for a in row.form)
                    if l.endswith(':75'): check(kl,n,row,pair['75',q])
                    elif l.endswith(':81'): check(kl,n,row,pair['81',q,L['a']])
                    elif l.endswith(':84'): s='i' if row.form[own.IDS[q,0]] in (-4,-125) else 'j'; check(kl,n,row,pair['84',q,s,int(row.form[own.IDS[q,'r']]==128)])
                    else: check(kl,n,row,pair['87',q,'i' if (own.IDS[q,0] in row.form) else 'j'])
                elif ':capacity:' in l:
                    v=out.get(('cap',L['d'],L['dest'],L['b']),np.zeros(5)); r,pi,pz,xx,en=v
                    check(kl,n,row,np.array([[pz,xx],[xx,en]]) if kl[0]=='G' else (r,10*r-9*pi,10*r-9*pz,pi-en)[n%4])
                else:
                    d=own.DEG[n//7]; k=n%7
                    if k<2: check(kl,n,row,0); z=k+1; assert abs(split(row,0)-out['fan1',d,z,'s'])<1e-7 and abs(split(row,1)-out['fan1',d,z,'c'])<1e-7
                    elif k<5: check(kl,n,row,0); z=k-2; assert abs(split(row,1)-out['fan2',d,z,'c'])<1e-7 and abs(split(row,0)-out['fan2',d,z,'s'])<1e-7
                    elif k==5: check(kl,n,row,out['fan3',d,'p']+out['fan3',d,'m'])
                    else: check(kl,n,row,out['fan4',d,'p']+out['fan4',d,'m'])
        print(arg,'edges',int(cfg.adj.sum())//2,'leaves',len(lf),'names',len(G),'largest deviation of a variable %.1e'%dv,'of a row (relative) %.1e'%worst,'%.1fs'%(time.time()-t0),flush=True); assert dv<1e-9
    print('configurations',done,'types met',len(seen)); 
    for kl in LINES: print(*kl,'rows',len(ROW[kl]),'met with a nonzero term',int(hit[kl].sum()),'deviations',dev[kl])
    pickle.dump((seen,{kl:hit[kl] for kl in LINES}),open('witness_%s.pkl'%args[0].replace(':','_').replace('/','_'),'wb'))
def wide(a,seed):
    """formal configuration with probabilities spread by a factor of up to 10 and complex overlaps: same conditions as bench.gram (zeros, row sums), F not positive"""
    rng=np.random.default_rng(1000+seed); C=[list(range(10*c,10*c+10)) for c in range(3)]; p=np.concatenate([(lambda w:w/w.sum())(rng.uniform(.1,1,10)) for _ in range(3)]); F=np.diag(p).astype(complex)
    for A in range(3):
        for B in range(A):
            I,J=np.nonzero(a[np.ix_(C[A],C[B])]); n=len(I); M=np.zeros((20,n)); M[I,range(n)]=1; M[10+J,range(n)]=1; b=np.concatenate([p[C[A]],p[C[B]]]); z=.05*(rng.normal(size=n)+1j*rng.normal(size=n)); z=z+np.linalg.lstsq(M,b-M@z,rcond=None)[0]; assert abs(M@z-b).max()<1e-12
            for i,j,v in zip(I,J,z): F[10*A+i,10*B+j]=v; F[10*B+j,10*A+i]=np.conj(v)
    return evalmodel.Config(C,a,F)
def planted(f,k):
    N=[int(w,16) for w in open(f).read().split('\n')[k].split()[:30]]; a=np.array([[bool(N[i]>>j&1) for j in range(30)] for i in range(30)]); assert (a==a.T).all(); return a
if __name__=='__main__': main(sys.argv[1:])
