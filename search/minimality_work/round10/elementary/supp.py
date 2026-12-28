"""Which pair types can have positive frequency at all? Presolve, then one linear program on the counting rows: maximal support of the frequencies.
usage: supp.py MODEL KEEP.txt OUT.txt"""
import sys; from red import *
name,keep,out=sys.argv[1:4]; m=load(name); K=[int(x) for x in open(keep).read().split()]; t=time.time(); okP=np.array([x.replace('.py:apply','').replace('.py','') not in ALWAYS and x.replace('.py','') not in ALWAYS for x in m.tags['pos']]); z=presolve(m,K,okP); al=[k for k in K if not z[k]]; print('allowed',len(K),'after presolve',len(al),'zero variables',int(z.sum()),'%.0fs'%(time.time()-t),flush=True)
# counting variables: frequencies and split frequencies
cnt=np.zeros(m.n,bool); cnt[list(m.types)]=True
for k,i in m.ids.items():
    if k[0]=='through' and k[3]==0: cnt[i]=True
cnt&=~z; bad=(~cnt&~z).astype(float); E,P=abs(m.E).sign(),abs(m.P).sign(); re=np.flatnonzero((E@bad==0)&(E@cnt.astype(float)>0)); rp=np.flatnonzero((P@bad==0)&(P@cnt.astype(float)>0)&okP); V=np.flatnonzero(cnt); print('counting rows',len(re),len(rp),'variables',len(V))
A=np.array(al); ix=-np.ones(m.n,int); ix[V]=np.arange(len(V)); from scipy.optimize import linprog; n,k=len(V),len(A); S=sparse.csr_matrix((np.ones(k),(np.arange(k),ix[A])),shape=(k,n)); r=linprog(np.concatenate([np.zeros(n),-np.ones(k)]),A_ub=sparse.vstack([sparse.hstack([-m.P[rp][:,V],sparse.csr_matrix((len(rp),k))]),sparse.hstack([-S,sparse.identity(k)])]),b_ub=np.zeros(len(rp)+k),A_eq=sparse.hstack([m.E[re][:,V],sparse.csr_matrix((len(re),k))]),b_eq=np.zeros(len(re)),bounds=[(0,None)]*n+[(0,1)]*k,method='highs')
print(r.status,r.message); s=r.x[n:]; print('support',int((s>1e-6).sum()),'values',np.unique(np.round(s,3))[:5]); L=[int(a) for a,v in zip(A,s) if v>1e-6]; open(out,'w').write(' '.join(map(str,L))); from collections import Counter; C=Counter(); f=lambda a:min(a,a[::-1])
for x in L: k0,a,b=m.types[x]; [C.update([y]) for y in {f(a),f(b)}]
print(dict(sorted(C.items())),'%.0fs'%(time.time()-t)); O=set(int(x) for x in open('orig.txt').read().split()) if name[1]=='0' else set(); print('in the original list',len(set(L)&O),'of',len(O))
