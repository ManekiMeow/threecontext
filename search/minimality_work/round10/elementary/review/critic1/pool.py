"""collect graphs of all collections that lie around, find for every type name of the model a graph that contains it (the graph may contain other, impossible pairs)."""
from own import *; import glob,time
M=Model(); reps=M.reps; m=lambda z:(z[1],z[0],z[2])
def canon():
    d={}
    for k in reps:
        c,e,n=k
        for fl in (0,1):
            for ex in ((0,1) if c[1]==0 else (0,)):
                q=n
                if c[1]==0:
                    if fl: q=tuple(m(z) for z in q)
                    if ex: q=(q[0],q[2],q[1])
                elif fl: q=(m(q[1]),m(q[0]),m(q[2]))
                d[c,e,tuple(q)]=k
    return d
CAN=canon(); pc=lambda v:bin(v).count('1')
def names(N):
    out=set(); MK=[1023<<10*c for c in range(3)]
    for i in range(30):
        for j in range(i):
            X,W=j//10,i//10; a,b=j,i
            if X==W: orders=[(X,(X+1)%3,(X+2)%3)]; kind=0
            else: orders=[(X,W,3-X-W)]; kind=1
            for o in orders:
                q=[]
                for c in o: mk=MK[c]&~(1<<a)&~(1<<b); x,y=N[a]&mk,N[b]&mk; q.append((pc(x&~y),pc(y&~x),pc(x&y)))
                k=CAN.get(((0,kind),((0,1),) if N[a]>>b&1 else (),tuple(q)))
                if k: out.add(k)
    return out
def from_text(f):
    G=[]
    for line in open(f):
        w=line.split(); w=w[1:] if len(w)==31 else w
        if len(w)==30:
            try: N=[int(v,16) for v in w]
            except ValueError: continue
            if all((N[i]>>j&1)==(N[j]>>i&1) for i in range(30) for j in range(30)) and all(N[i]&(1023<<10*(i//10))==0 for i in range(30)): G.append(N)
    return G
if __name__=='__main__':
    t0=time.time(); R='/tmp/claude-0/s/787916103361/scratchpad/review/'; pool=[[sum(1<<j for j in range(30) if a[i,j]) for i in range(30)] for a in COV]; src=['cov']*len(pool)
    for f in glob.glob(R+'types/*.txt')+glob.glob(R+'plant/*.txt')+glob.glob(R+'*/planted*.txt'):
        G=from_text(f); print(f[len(R):],len(G)); pool+=G; src+=[f[len(R):]]*len(G)
    left=set(reps); pick_=[]; S=[]
    for N in pool: S.append(names(N))
    print('graphs',len(pool),'names met',len(set().union(*S)),'of',len(reps),'%.0fs'%(time.time()-t0),flush=True)
    # greedy cover, first the genuine graphs
    while left:
        k=max(range(len(pool)),key=lambda q:len(S[q]&left))
        if not S[k]&left: break
        pick_.append(k); left-=S[k]
    print('cover with',len(pick_),'graphs, not met',len(left),Counter(src[k] for k in pick_).most_common(8),'%.0fs'%(time.time()-t0)); pickle.dump(([pool[k] for k in pick_],[src[k] for k in pick_],left),open('pool.pkl','wb')); print(sorted(left)[:12])
