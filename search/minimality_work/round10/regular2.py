"""Longer search for regular graphs: fewest irregular pairs, 95-100 edges; report theta."""
import sys; from simple_core import *; sys.path.insert(0,S+'ten'); from lib import theta
from cg import classes
seed,secs,out=int(sys.argv[1]),float(sys.argv[2]),sys.argv[3]; rnd=random.Random(7000+seed); P=pickle.load(open('none.pkl','rb'))['pairs']; t0=time.time(); best=[]
def edges(g): return [{10*x+b for x in range(3) for b in range(10) if g.n[v][x]>>b&1} for v in range(30)]
for t in (1,2):
    for s,k in pickle.load(open(f'regular_{t}.pkl','rb')): g=Gr.__new__(Gr); g.n=[list(r) for r in k]; best.append((s[0]+s[2],s,g))
while time.time()-t0<secs:
    best.sort(key=lambda q:q[0]+.7*max(0,98-q[1][3])); lo=rnd.choice((95,96,97,98)); w=rnd.choice((0.,.7,1.)); f=lambda h:(lambda s:-(s[0]+s[2])+w*min(s[3],99)-pen(s,lo,lo+4)-(3 if s[4]<1 else 0))(stats(h))
    src=rnd.choice(best[:8])[2] if rnd.random()<.75 else rnd.choice(pool); (v,g),n=anneal(f,src,rnd.choice((8,16,25)),rnd,rnd.choice((1.5,2.5,4.))); s=stats(g)
    if pen(s,94,102)==0 and s[4]>=1 and classes(P,g) and all(q[2].key()!=g.key() for q in best): best.append((s[0]+s[2],s,g))
best.sort(key=lambda q:q[0]+.7*max(0,98-q[1][3])); R=[]
for q,s,g in best[:10]: th=theta(edges(g),30); R.append((th,s,g.key())); print('irregular',q,'(>=2: %d none: %d)'%(s[0],s[2]),'regular',s[1],'edges',s[3],'low',s[4],'min side',s[5],'max deg',s[6],'theta %.4f'%th,flush=True)
pickle.dump(R,open(out,'wb'))
