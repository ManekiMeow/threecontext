"""Control of Lemma 2 (list of pair types): random maximal triangle-free (10,10,10) graphs that satisfy facts 2, 4, 6 of conditions.txt, tested directly on the graph;
every pair must have a type of the list of types_own.py.  usage: types_random.py SECONDS SEED"""
import sys,time; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); t0=time.time()
from bench import _G,types,np,random; from types_own import enumerate_types; from collections import Counter
S=set(enumerate_types()); T=float(sys.argv[1]); rnd=random.Random(int(sys.argv[2])); _G['rnd'].seed(int(sys.argv[2])); mask=[sum(1<<v for v in range(10*c,10*c+10)) for c in range(3)]; pc=lambda x:bin(x).count('1')
def facts(N,strict):
    for v in range(30):
        for c in range(3):
            if c!=v//10 and not N[v]&mask[c]: return 'an event without neighbour'
    for i in range(30):
        for j in range(30):
            if i//10!=j//10 and not N[i]>>j&1 and not N[i]&N[j]: raise AssertionError('not maximal')
    for a in range(3):
        if sum(any(pc(N[v]&mask[b])==1 for b in range(3) if b!=a) for v in range(10*a,10*a+10))>1: return 'two leaves in a context'
        b,c=[x for x in range(3) if x!=a]
        for i in range(10*a,10*a+10):                                            # two events of a context are joined by a path of length three
            for j in range(10*a,i):
                if N[i]==N[j]: return 'equal neighbourhoods'
        for b in range(3):
            if b==a: continue
            U=[0]*1024
            for s in range(1,1023):
                l=s&-s; U[s]=U[s^l]|N[10*a+l.bit_length()-1]&mask[b]; k=pc(s)
                if pc(U[s])<k+(1 if strict and 2<=k<=8 else 0): return 'expansion'
    return ''
n=0; why=Counter(); bad=0; seen=set(); weak=0
while time.time()-t0<T:
    N=_G['graph'](); n+=1; w=facts(N,False)
    if w: why[w]+=1; continue
    weak+=1; why['strict' if not facts(N,True) else 'only Hall']+=1; a=np.array([[bool(N[i]>>j&1) for j in range(30)] for i in range(30)]); d=[tuple(int(a[i,10*c:10*c+10].sum()) for c in range(3) if c!=i//10) for i in range(30)]
    q=set(types(a)); seen|=q; m=q-S
    # an event with a single neighbour whose only neighbour it is contradicts fact 4 (p_x < p_y < p_x); such graphs are not realizations
    pend=any(a[i,10*c:10*c+10].sum()==1 and a[int(np.flatnonzero(a[i,10*c:10*c+10])[0])+10*c,10*(i//10):10*(i//10)+10].sum()==1 for i in range(30) for c in range(3) if c!=i//10)
    if m and not pend: bad+=1; print('NOT IN THE LIST',list(m)[:3])
    why['isolated edge']+=pend
print('graphs',n,'with the facts (Hall only)',weak,dict(why),'ordered types seen',len(seen&S),'graphs with a type outside the list',bad,'%.0fs'%(time.time()-t0))
