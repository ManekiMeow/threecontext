"""Checks graphs found by plant.cpp (properties recomputed here from the definitions) and compares all their pair types with the lists of the authors.
usage: check_graphs.py FILE ..."""
import sys; from itertools import combinations; from collections import Counter
from enumerate_types import *
names=pickle.load(open(SCR+'/review/rows/names.pkl','rb')); num={}
for q,i in names['ids'].items():
    if isinstance(q,tuple) and len(q)==2 and q[1]=='r' and isinstance(q[0],tuple):
        for w in orbit(q[0]): num[w]=i
LIST={int(x) for x in open(SCR+'/elem/keep_two_mid_three.txt').read().split()}; NOLEAF={int(x) for x in open(SCR+'/elem/keep_noleaf.txt').read().split()}
CTX=[set(range(10*c,10*c+10)) for c in range(3)]
def props(N):
    """list of violated properties of the graph with neighbour sets N"""
    bad=[]; E=lambda x,y:y in N[x]
    for x in range(30):
        if N[x]&CTX[x//10]: bad.append('edge inside a context')
        for y in range(30):
            if (y in N[x])!=(x in N[y]): bad.append('not symmetric')
            if x//10!=y//10:
                if E(x,y) and N[x]&N[y]: bad.append('triangle')
                if not E(x,y) and not N[x]&N[y]: bad.append('not maximal')
    for a in range(3):
        for b in range(3):
            if a==b: continue
            nb=[frozenset(N[10*a+i]&CTX[b]) for i in range(10)]
            if len(set(nb))<10: bad.append('equal neighbourhoods')
            un={0:frozenset()}
            for m in range(1,1024):
                l=(m&-m).bit_length()-1; un[m]=un[m&(m-1)]|nb[l]; s=bin(m).count('1')
                if len(un[m])<(s+1 if 2<=s<=8 else s): bad.append('expansion %d'%s)
        for x,y in combinations(sorted(CTX[a]),2):      # path x-b-c-y through the two other contexts, in one of the two orders
            if not any(N[u]&(N[y]-CTX[u//10]) for u in N[x]): bad.append('no path of length three')
        lf=[x for x in CTX[a] if any(len(N[x]&CTX[b])==1 for b in range(3) if b!=a)]
        if len(lf)>1: bad.append('two leaves in a context')
        for x in lf:
            for b in range(3):
                if b!=a and len(N[x]&CTX[b])==1 and len(N[next(iter(N[x]&CTX[b]))]&CTX[a])==1: bad.append('isolated edge')
    return bad
def leaves(N): return [x for x in range(30) if any(len(N[x]&CTX[b])==1 for b in range(3) if b!=x//10)]
def typeset(N):
    S=set()
    for i in range(30):
        for j in range(30):
            if i==j: continue
            A,B=i//10,j//10; t=int(A!=B)
            for order in ([(A,x,3-A-x) for x in range(3) if x!=A] if t==0 else [(A,B,3-A-B)]):
                n=tuple((len((N[i]-N[j]-{j})&CTX[c]),len((N[j]-N[i]-{i})&CTX[c]),len(N[i]&N[j]&CTX[c])) for c in order)
                S.add(((0,t),((0,1),) if j in N[i] else (),n))
    return S
def read(f):
    for w in open(f).read().split('\n'):
        w=w.split()
        if len(w)>=30: yield [{y for y in range(30) if int(m,16)>>y&1} for m in w[:30]]
if __name__=='__main__':
    seen=set(); n=0; lv=Counter(); outside=Counter(); deg=Counter()
    for f in sys.argv[1:]:
        for N in read(f):
            b=props(N); assert not b,(f,n,Counter(b)); n+=1; L=leaves(N); lv[len(L)]+=1; T=typeset(N)
            for q in T:
                r=num.get(q)
                if r is None or r not in LIST or (not L and r not in NOLEAF): outside[q]+=1
                else: seen.add(r)
            for x in range(30): deg[tuple(sorted(len(N[x]&CTX[b]) for b in range(3) if b!=x//10))]+=1
    print('graphs',n,'number of leaves',dict(sorted(lv.items())),'types met',len(seen),'of',len(LIST),'(without leaves',len(seen&NOLEAF),'of',len(NOLEAF),') OUTSIDE THE LIST',len(outside),list(outside.items())[:5])
    print('degree classes met',dict(sorted(deg.items())))
    inv={}
    for q,i in num.items(): inv.setdefault(i,q)
    open('open_types.txt','w').write('\n'.join(str(inv[i]) for i in sorted(LIST-seen)))
