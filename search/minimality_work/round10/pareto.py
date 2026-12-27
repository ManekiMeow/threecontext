"""Trade-off between edges and irregular same-context pairs in genuine maximal triangle-free graphs with allowed profiles."""
import sys; from simple_core import *; from cg import classes
seed,secs=int(sys.argv[1]),float(sys.argv[2]); rnd=random.Random(500+seed); P=pickle.load(open('none.pkl','rb'))['pairs']; t0=time.time(); best={}; src=[]
def fk(k): g=Gr.__new__(Gr); g.n=[list(r) for r in k]; return g
for t in (1,2): src+=[fk(q[2]) for q in pickle.load(open(f'reg2_{t}.pkl','rb'))]+[fk(q[1]) for q in pickle.load(open(f'regular_{t}.pkl','rb'))]
def put(g):
    s=stats(g); e=s[3]; q=s[0]+s[2]
    if classes(P,g) is not None and (e not in best or q<best[e][0]): best[e]=(q,s,g); return True
for g in src+pool: put(g)
while time.time()-t0<secs:
    e=rnd.choice((95,96,97,98,99,100,101,102)); f=lambda h:(lambda s:-(s[0]+s[2])-3*abs(s[3]-e)-3*max(0,1-s[5])-3*max(0,s[6]-9))(stats(h)); c=[best[x][2] for x in (e-1,e,e+1) if x in best]
    (v,g),n=anneal(f,rnd.choice(c) if c and rnd.random()<.8 else rnd.choice(pool),5,rnd,rnd.choice((1.5,3.,5.))); put(g)
print('edges: fewest irregular pairs found',{e:best[e][0] for e in sorted(best) if 93<=e<=104},flush=True); pickle.dump({e:(q,s,g.key()) for e,(q,s,g) in best.items()},open(f'pareto_{seed}.pkl','wb'))
