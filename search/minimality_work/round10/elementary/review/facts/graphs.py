"""Combinatorial facts on random maximal triangle-free (10,10,10) graphs (own generator).
For every graph (no further property assumed):  adjacent <=> no common neighbour in the third context;  N_Y(i) inside N_Y(j) <=> N_Z(j) inside N_Z(i);  leaf rule d_Z(x)=10-d_Z(y);
an i-Y-Z-j path exists <=> N_Y(i) is not inside N_Y(j).
For graphs that in addition satisfy facts 2, 4, 6 (strict expansion, at most one leaf per context, mutual single neighbours excluded): all pair types are in the list of typelist.py."""
import random,sys,time; from collections import Counter; import typelist
LIST=typelist.mine(); C=[range(10*k,10*k+10) for k in range(3)]; mask=[sum(1<<v for v in c) for c in C]; pc=lambda x:x.bit_count()
def graph(rnd,leaves):
    """greedy completion in a random order with random weights; 'leaves' pairs (x,y): x gets no second neighbour in the context of y as long as possible"""
    N=[0]*30; L=[(i,j) for i in range(30) for j in range(i+1,30) if i//10!=j//10]; w=[rnd.random()**2 for _ in range(30)]; s=rnd.choice((0,.5,1,2)); L.sort(key=lambda e:rnd.random()-s*(w[e[0]]+w[e[1]])*rnd.random())
    late=set()
    for x,y in leaves: late|={(min(x,v),max(x,v)) for v in C[y//10] if v!=y}
    for i,j in [(min(e),max(e)) for e in leaves]+[e for e in L if e not in late]+[e for e in L if e in late]:
        if not N[i]>>j&1 and not N[i]&N[j]: N[i]|=1<<j; N[j]|=1<<i
    return N
def balanced(rnd,leaves):
    """completion that prefers pairs with few neighbours in each other's context (more regular graphs)"""
    N=[0]*30; late=set(); temp=rnd.choice((.3,.7,1.5))
    for x,y in leaves: late|={(min(x,v),max(x,v)) for v in C[y//10] if v!=y}
    for i,j in [(min(e),max(e)) for e in leaves]:
        if not N[i]&N[j]: N[i]|=1<<j; N[j]|=1<<i
    L=[(i,j) for i in range(30) for j in range(i+1,30) if i//10!=j//10 and not N[i]>>j&1]
    while L:
        L=[(i,j) for i,j in L if not N[i]&N[j]]
        if not L: break
        i,j=min(L,key=lambda e:pc(N[e[0]]&mask[e[1]//10])+pc(N[e[1]]&mask[e[0]//10])+temp*rnd.random()*2+100*(e in late)); N[i]|=1<<j; N[j]|=1<<i; L.remove((i,j))
    return N
def good(N):
    for a in range(3):
        lv=0
        for b in range(3):
            if a==b: continue
            R=[N[i]&mask[b] for i in C[a]]; U=[0]*1024
            if len(set(R))<10: return False          # fact 2: in a maximal graph two events without a path in either order have the same neighbours
            for s in range(1,1024):
                l=s&-s; U[s]=U[s^l]|R[l.bit_length()-1]; k=pc(s)
                if pc(U[s])<k+(2<=k<=8): return False
        if sum(any(pc(N[v]&mask[b])==1 for b in range(3) if b!=a) for v in C[a])>1: return False
    return not any(pc(N[i]&mask[j//10])==1==pc(N[j]&mask[i//10]) for i in range(30) for j in range(30) if N[i]>>j&1)
def main(seconds,seed):
    rnd=random.Random(seed); t=time.time(); n=ok=0; lf=Counter(); seen=Counter(); miss=Counter(); rule=0
    while time.time()-t<seconds:
        lv=[]; 
        for c in rnd.sample(range(3),rnd.choice((0,1,1,2,3))): y=rnd.choice([v for v in range(30) if v//10!=c]); lv.append((10*c+rnd.randrange(10),y))
        N=balanced(rnd,lv) if n%4 else graph(rnd,lv); n+=1
        for i in range(30):
            for j in range(30):
                a,b=i//10,j//10
                if a<b: assert bool(N[i]>>j&1)==(not N[i]&N[j])
                if a==b and i!=j:
                    for y in range(3):
                        if y==a: continue
                        z=3-a-y; Yi,Yj,Zi,Zj=N[i]&mask[y],N[j]&mask[y],N[i]&mask[z],N[j]&mask[z]; inside=not Yi&~Yj
                        assert inside==(not Zj&~Zi); path=any(N[v]&Zj for v in C[y] if Yi>>v&1); assert path==(not inside)
                if a!=b and N[i]>>j&1 and pc(N[i]&mask[b])==1: z=3-a-b; assert pc(N[i]&mask[z])==10-pc(N[j]&mask[z]); rule+=1
        if not good(N): continue
        ok+=1; lf[sum(min(pc(N[v]&mask[b]) for b in range(3) if b!=v//10)==1 for v in range(30))]+=1
        for i in range(30):
            for j in range(30):
                if i==j: continue
                a,b=i//10,j//10
                for o in ([(a,x,3-a-x) for x in range(3) if x!=a] if a==b else [(a,b,3-a-b)]):
                    q=[]
                    for c in o: x=N[i]&mask[c]&~(1<<j); y=N[j]&mask[c]&~(1<<i); q.append((pc(x&~y),pc(y&~x),pc(x&y)))
                    k=((0,int(a!=b)),((0,1),) if N[i]>>j&1 else (),tuple(q)); seen[k]+=1
                    if k not in LIST: miss[k]+=1
    print('outside:',list(miss.items())[:12])
    print('graphs',n,', leaf rule met',rule,'times, graphs with facts 2,4,6:',ok,', leaves',dict(sorted(lf.items())),', types seen',len(seen),'of',len(LIST),', types outside the list',len(miss))
if __name__=='__main__': main(float(sys.argv[1]) if len(sys.argv)>1 else 60,int(sys.argv[2]) if len(sys.argv)>2 else 1)
