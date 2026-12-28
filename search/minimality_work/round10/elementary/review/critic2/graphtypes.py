"""Graphs that have the properties of facts 2, 4, 6, 7 (checked directly: maximal triangle-free, expansion for all sets of events, at most one event with a single neighbour per context):
every pair type must be in the list.  Prints also the graphs that violate a fact, and which types outside the list occur only there."""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *; from bench import _G; from mytypes import names
import glob,time
def facts(a):
    """None if all properties hold, otherwise the name of the first one that fails"""
    N=[[sum(1<<y for y in range(10) if a[i,10*c+y]) for c in range(3)] for i in range(30)]
    for i in range(30):
        for j in range(i):
            if i//10!=j//10:
                k=3-i//10-j//10; com=N[i][k]&N[j][k]
                if a[i,j] and com: return 'triangle'
                if not a[i,j] and not com: return 'not maximal'
            if i//10!=j//10 and a[i,j] and N[i][j//10]&(N[i][j//10]-1)==0==N[j][i//10]&(N[j][i//10]-1): return 'mutual single neighbours'      # excluded by p_x < p_y and p_y < p_x
    for A in range(3):
        if sum(any(bin(N[10*A+i][c]).count('1')==1 for c in range(3) if c!=A) for i in range(10))>1: return 'two leaves'
        for B in range(3):
            if A==B: continue
            n=[N[10*A+i][B] for i in range(10)]; u=[0]*1024
            for m in range(1,1024):
                l=m&-m; u[m]=u[m^l]|n[l.bit_length()-1]; s=bin(m).count('1'); t=bin(u[m]).count('1')
                if t<(s+1 if 2<=s<=8 else s): return 'expansion %d'%s
    return None
if __name__=='__main__':
    L=names(True); W=names(False); st=Counter(); seen=set(); bad=Counter(); t=time.time(); G=[]
    for f in ('graphs.txt','graphs2.txt'):
        for l in open(R10+'/'+f).read().split('\n'):
            if not l.strip(): continue
            r=[tuple(int(x,16) for x in w.split(',')) for w in l.split()]; a=np.zeros((30,30),bool)
            for i,m in enumerate(r):
                for c in range(3):
                    for y in range(10):
                        if m[c]>>y&1: a[i,10*c+y]=True
            G.append((f,a))
    for f in glob.glob('/tmp/claude-0/s/787916103361/scratchpad/review/incidence/graphs_*.pkl'):
        for l in pickle.load(open(f,'rb')).values(): G+=[('walk',a) for a in l]
    for k in range(400):
        _G['rnd'].seed(10**6+k); N=_G['graph'](); G.append(('random',np.array([[bool(N[i]>>j&1) for j in range(30)] for i in range(30)])))
    for f,a in G:
        q=facts(a); st[f,q]+=1; T=set(types(a))
        if q is None:
            seen|=T; assert T<=L,('type outside the list',sorted(T-L)[:3])
        elif not T<=L: bad[q]+=1
        if time.time()-t>95: print('stopped'); break
    print('graphs',len(G)); [print(k,v) for k,v in sorted(st.items(),key=str)]; print('types met on graphs with all properties',len(seen),'of',len(L),'; graphs without a property that have a type outside the list',dict(bad),'%.0fs'%(time.time()-t))
