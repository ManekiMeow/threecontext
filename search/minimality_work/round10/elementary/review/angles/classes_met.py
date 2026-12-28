import sys,pickle; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review/angles')
from bench import *
from target_graphs import orbit
d=pickle.load(open(ROWS+'names.pkl','rb')); allow={int(x) for x in open(SCR+'/elem/keep_two_mid_three.txt').read().split()}; good={q for q in d['reps'] if d['ids'][q,'r'] in allow}
met=set(); C=Counter(); L=Counter(); n=0
for f in sys.argv[1:]:
    z=pickle.load(open(f,'rb')); met|=set(z['met'])
    for a in z['graphs']:
        n+=1; e=a.reshape(30,3,10).sum(2); D=set(); lv=0
        for x in range(30):
            q=tuple(sorted(int(e[x,c]) for c in range(3) if c!=x//10)); D.add(q); lv+=q[0]==1
        for q in D: C[q]+=1
        L[lv]+=1
print('graphs',n,'number of leaves',dict(sorted(L.items())),'classes (sorted degrees) and number of graphs with them',dict(sorted(C.items())))
def degs(q):
    c,edge,k=q; b=int(bool(edge)); return ((k[1][0]+k[1][2]+b*(c[1]==1),k[2][0]+k[2][2]),((k[1][1]+k[1][2],k[2][1]+k[2][2]) if c[1]==0 else (k[0][1]+b,k[2][1]+k[2][2])))
un=Counter()
for q in good-met: un[tuple(sorted(tuple(sorted(x)) for x in degs(q)))]+=1
print('unreached allowed types by the two degree classes',len(good-met)); print(dict(sorted(un.items())))
