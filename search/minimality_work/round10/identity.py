"""Check: sum (d1-d2)^2 = 4E - 330 + sum over cross non-edges (m-1)(m-2) - 2 sum over same-context pairs (b-1)(c-1)."""
from simple_core import *
rnd=random.Random(5); ok=0; G=list(pool)
for _ in range(300): h=rnd.choice(pool).copy(); [h.flip(a,b) for a,b in rnd.sample([(a,10*x+b) for a in range(30) for x in range(a//10+1,3) for b in range(10) if h.n[a][x]>>b&1],rnd.randrange(1,30))]; G.append(h)
for g in G:
    n=g.n; E=sum(bc(x) for r in n for x in r)//2; L=0; R=4*E-330
    for v in range(30): d=[bc(n[v][x]) for x in range(3) if x!=v//10]; L+=(d[0]-d[1])**2
    for v in range(30):
        for w in range(v+1,30):
            if v//10==w//10: b,c=[bc(n[v][x]&n[w][x]) for x in range(3) if x!=v//10]; R-=2*(b-1)*(c-1)
            elif not n[v][w//10]>>(w%10)&1: m=bc(n[v][3-v//10-w//10]&n[w][3-v//10-w//10]); R+=(m-1)*(m-2)
    ok+=L==R
print('identity holds on',ok,'of',len(G),'triangle-free graphs')
