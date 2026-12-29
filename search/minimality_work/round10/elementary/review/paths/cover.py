"""greedy cover: few graphs that show all pair types met by the walks; writes out/cover.npy (adjacencies) and prints what is covered"""
import numpy as np,sys,glob; from collections import Counter
T={}; keep={}
for l in open('out/types.txt'):
    v=list(map(int,l.split())); T[v[1],v[2],tuple(v[3:12])]=v[0]; keep[v[0]]=v[12]
pc=lambda x:bin(x).count('1')
def types(N):
    s=set()
    for i in range(30):
        for j in range(30):
            if i==j: continue
            A,B=i//10,j//10; ed=N[i]>>j&1
            for o in ([(A,x,3-A-x) for x in range(3) if x!=A] if A==B else [(A,B,3-A-B)]):
                q=[]
                for c in o: x=(N[i]&~(1<<j))>>10*c&1023; y=(N[j]&~(1<<i))>>10*c&1023; q+=[pc(x&~y),pc(y&~x),pc(x&y)]
                s.add(T[int(A!=B),ed,tuple(q)])
    return s
G=[]; seen=set()
for f in sorted(glob.glob('out/nov*.txt'),key=len):
    for l in open(f):
        N=tuple(int(a,16) for a in l.split())
        if len(N)==30 and N not in seen: seen.add(N); G.append(N)
S=[types(N) for N in G]; left=set().union(*S); print('graphs',len(G),'types',len(left),'of',len(keep),'kept ones',sum(keep[a] for a in left),'of',sum(keep.values())); out=[]
import heapq
h=[(-len(s),k) for k,s in enumerate(S)]; heapq.heapify(h)
while left:
    n,k=heapq.heappop(h); m=len(S[k]&left)
    if m and (not h or -h[0][0]<=m): out.append(k); left-=S[k]
    elif m: heapq.heappush(h,(-m,k))
A=np.array([[[G[k][i]>>j&1 for j in range(30)] for i in range(30)] for k in out],bool); np.save('out/cover.npy',A); print('cover',len(out),'graphs; with a leaf',sum(any(min(a[i,10*c:10*c+10].sum() for c in range(3) if c!=i//10)==1 for i in range(30)) for a in A))
