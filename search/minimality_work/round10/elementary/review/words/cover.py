"""greedy cover: smallest set of graphs from h2.txt with all pair types (same context, and edges) that occur there; writes pool.pkl (list of 30 neighbour masks), prints the types never met"""
import pickle; from collections import Counter
from graphs import pc,MASK
G=[[int(x,16) for x in l.split()] for l in open('h2.txt') if l.strip()]
def types(N):
    s=set(); D=[[pc(N[i]&m) for m in MASK] for i in range(30)]
    for i in range(30):
        a=i//10
        for b in range(3):
            if b==a: continue
            c=3-a-b
            for j in range(10*a,10*a+10):
                if j!=i: s.add((0,0,D[i][b],D[i][c],D[j][b],D[j][c],pc(N[i]&N[j]&MASK[b]),pc(N[i]&N[j]&MASK[c])))
            for j in range(10*b,10*b+10):
                if N[i]>>j&1: s.add((1,1,D[i][b],D[i][c],D[j][a],D[j][c],0,0))
    return s
T=[types(N) for N in G]; want={tuple(map(int,l.split())) for l in open('targets.txt')}; cov=set(); out=[]
while True:
    k=max(range(len(G)),key=lambda k:len(T[k]-cov))
    if not T[k]-cov: break
    out.append(G[k]); cov|=T[k]
print('graphs',len(out),'types met (all orientations)',len(cov),'targets',len(want&cov),'of',len(want)); miss=sorted(want-cov); print('never met: same context',sum(q[0]==0 for q in miss),'edges',sum(q[0] for q in miss))
e=[q for q in miss if q[0]]; s=[q for q in miss if not q[0]]; print(Counter(tuple(sorted((q[2:4],q[4:6]))) for q in s)); print([q[2:6] for q in e]); pickle.dump(out,open('pool.pkl','wb'))
