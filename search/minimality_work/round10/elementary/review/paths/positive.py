"""Signs of the witnesses on true three-context paradoxes (positive semidefinite Gram matrix, triangle-free): H33, blow-ups and further realizations of the project (read only), each once with its
support graph and once with a maximal triangle-free completion. The witnesses of witness.py contain no count of ten, so they apply to every context size; the cap is replaced by 10/9 (Lemma 1.1)."""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review/paths')
from bench import *; import witness; R3='/home/user/threecontext/search/minimality_work/round3'; sys.path.insert(0,R3+'/verify-d20'); import rlz; from pair_intersection import h33,blowup; import time
def complete(a,ctx,rng):
    a=a.copy(); n=len(a); col=np.zeros(n,int)
    for k,c in enumerate(ctx): col[c]=k
    P=[(i,j) for i in range(n) for j in range(i) if col[i]!=col[j]]; rng.shuffle(P)
    for i,j in P:
        if not a[i,j] and not (a[i]&a[j]).any(): a[i,j]=a[j,i]=True
    return a
src=open(witness.__file__).read(); assert src.count('n=30;')==1; ns={}; exec(compile(src.replace('n=30;','n=len(F);').replace('np.zeros(30,complex)','np.zeros(len(F),complex)'),'witness_n','exec'),ns); direct=ns['direct']
L=[h33()]+[blowup(x) for x in ('point-C','point-B','B-C')]+rlz.extra_realizations(); t=time.time(); worst=Counter(); num=Counter(); eq=0.; eqs=Counter(); several=0.; T=float(sys.argv[1]) if len(sys.argv)>1 else 80
for q,R in enumerate(L):
    if time.time()-t>T: print('stopped before',q); break
    G=R.V.conj().T@R.V; s=R.V.conj().T@R.psi; F=np.diag(np.conj(s))@G@np.diag(s); F=np.diag(s)@G@np.diag(np.conj(s)) if abs(F.sum()-9)>1e-6 else F; ctx=[list(map(int,x)) for x in R.I]; p=np.real(np.diag(F))
    if p.min()<1e-9: continue
    a=(abs(F)>1e-12)&~np.eye(len(F),dtype=bool); assert np.linalg.eigvalsh(F)[0]>-1e-12 and p.max()<=1/9+1e-12
    for ex in (0,1):
        b=complete(a,ctx,np.random.default_rng(q)) if ex else a; assert not (np.linalg.matrix_power(b.astype(int),3).trace())
        cfg=evalmodel.Config(ctx,b,F); W=direct(cfg)
        for l,D in W.items():
            if l[0]=='E':          # line 130 is an equation only for classes whose pairs have at most one common neighbour in the context of the centre
                for k,v in D.items():
                    if l=='E wedges.py:apply:130' and W['m'][k]!={1}: several=max(several,abs(v.sum())); continue
                    eqs[l]=max(eqs[l],abs(v.sum())); num[l]+=1
            if l[0]=='I':
                for k,v in D.items():
                    v=(10*v[0]-9*v[1]) if np.ndim(v) else v; num[l]+=1; worst[l]=min(worst[l],v)
            if l in('G pathcov.py:apply:71',): eq=max(eq,abs(D['centre']-D['paths']).max())
        qs=[sum(abs(F[i,y])**2/(p[i]*p[y]) for y in range(len(F)) if b[i,y]) for i in range(len(F))]; num['configurations']+=1; num['complex']+=abs(F.imag).max()>1e-9; print(q,R.name,[len(c) for c in ctx],'completed' if ex else 'support','edges',int(b.sum())//2,'max of q_B+q_C %.4f'%max(qs),'max p %.4f'%p.max(),flush=True)
print('largest |sum| per equation line:',{k:'%.1e'%v for k,v in eqs.items()},'pathcov 71: %.1e'%eq); print('line 130, classes with pairs that have several common neighbours (no equation claimed): %.1e'%several); print('lowest value per inequality line:',{l:'%.1e'%worst[l] for l in num if l[0]=='I'}); print(dict(num))
