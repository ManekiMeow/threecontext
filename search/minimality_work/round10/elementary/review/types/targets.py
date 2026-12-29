"""targets for plant: usage targets.py list|weak|outside SEED OUT    list: my 3234 types; weak: types that only strictness excludes"""
import sys,random; from enumerate_types import *
mode,seed,out=sys.argv[1],int(sys.argv[2]),sys.argv[3]; rnd=random.Random(seed)
rep=lambda L:sorted({min(orbit(q)) for q in L})
L=rep(every()); 
if mode=='weak': S=set(L); L=[q for q in rep(every(set())) if q not in S]
rnd.shuffle(L); open(out,'w').write(''.join('%d %d %d  %s\n'%(k,q[0][1],bool(q[1]),' '.join(str(x) for c in q[2] for x in c)) for k,q in enumerate(L))); print(len(L))
