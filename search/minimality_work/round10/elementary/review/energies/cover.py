"""a small list of graphs that together contain all pair types met by the walks (greedy cover).  usage: cover.py OUT.npz IN.npz ..."""
import sys; sys.argv,args=['walk.py','/dev/null','0','0'],sys.argv; 
import io,contextlib
src=open('walk.py').read(); src=src[:src.index('start=[]')]; exec(src)
G=[]; 
for f in args[2:]:
    for a in np.load(f)['a']: N=[sum(1<<j for j in range(30) if a[i,j]) for i in range(30)]; G.append((typ(N),a))
allt=set().union(*(s for s,_ in G)); left=set(allt); out=[]
while left:
    k=max(range(len(G)),key=lambda i:len(G[i][0]&left)); out.append(G[k][1]); left-=G[k][0]
np.savez_compressed(args[1],a=np.array(out)); miss=[r for r in reps if r not in allt]
print('graphs',len(G),'types',len(allt),'of',len(reps),'cover by',len(out)); print('missing: same context',sum(r[0][1]==0 for r in miss),'edges',sum(bool(r[1]) for r in miss),'nonedges',sum(r[0][1]==1 and not r[1] for r in miss)); pickle.dump(miss,open('missing.pkl','wb'))
