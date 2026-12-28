"""Own enumeration of the pair types that the graph facts allow, independent of the code under review.

A pair type is (c, e, n): c = (0,0) two events i, j of the first context A, c = (0,1) i in A, j in B; e = ((0,1),) if i ~ j, else ();
n[a] = (number of events of context a, other than i and j, adjacent to i only, to j only, to both), a = 0,1,2 for the contexts A,B,C in the given order.

Necessary conditions for a completed graph (facts of section B of conditions.txt in brackets):
  every event has a neighbour in each other context (p > 0 and the row sums); N_B(i) and N_C(i) have no edges between them, so by Hall's condition [6]
  |N_B(i)| + |N_C(i)| <= 10; not (1,1): then by maximality [7] the neighbour y in B has 9 neighbours in C, so one in A, and p_i = p_y against [4].
  same context: a path i - y - z - j in one of the two orders [2]; B has an event adjacent to i only iff C has one adjacent to j only [7];
      |N_B(i) u N_B(j)| >= 2 and |common C-neighbours| + |N_B(i) u N_B(j)| <= 10 (Hall for the common C-neighbours, whose B-neighbours lie outside);
      not two leaves in a context [4]
  adjacent: no common neighbour; not N_B(i) = {j}, N_A(j) = {i} (p_i = p_j against [4]); if N_B(i) = {j} then N_C(i) = C - N_C(j) [7]
  not adjacent, different contexts: a common neighbour in C [7]; (number of common neighbours) + |N_B(i)| <= 10 and the same for j (Hall)
usage: types_own.py     compares with the list of the stored model"""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from itertools import product
def classes(): return [(a,b) for a in range(1,10) for b in range(1,10) if a+b<=10 and (a,b)!=(1,1)]
def enumerate_types():
    D=set(classes()); out=[]
    # same context
    tri=[(l,r,m) for l in range(10) for r in range(10) for m in range(10) if 1<=l+m<=9 and 1<=r+m<=9 and l+r+m<=10]
    for b in tri:
        for c in tri:
            di,dj=(b[0]+b[2],c[0]+c[2]),(b[1]+b[2],c[1]+c[2])
            if di not in D or dj not in D: continue
            if not (b[0] and c[1] or c[0] and b[1]): continue                 # a path of length three
            if (b[0]>0)!=(c[1]>0) or (c[0]>0)!=(b[1]>0): continue             # maximality
            if sum(b)<2 or sum(c)<2 or c[2]+sum(b)>10 or b[2]+sum(c)>10: continue
            if min(di)==1 and min(dj)==1: continue
            out.append(((0,0),(),((0,0,0),b,c)))
    for di in D:
        for dj in D:                                                          # di = (B,C) degrees of i, dj = (A,C) degrees of j
            # adjacent
            if di[1]+dj[1]<=10 and not (di[0]==1 and dj[0]==1) and (di[0]>1 or di[1]==10-dj[1]) and (dj[0]>1 or dj[1]==10-di[1]):
                out.append(((0,1),((0,1),),((0,dj[0]-1,0),(di[0]-1,0,0),(di[1],dj[1],0))))
            # not adjacent
            if di[0]<=9 and dj[0]<=9:
                for m in range(1,min(di[1],dj[1])+1):
                    if di[1]+dj[1]-m<=10 and m+di[0]<=10 and m+dj[0]<=10: out.append(((0,1),(),((0,dj[0],0),(di[0],0,0),(di[1]-m,dj[1]-m,m))))
    assert len(out)==len(set(out)); return out
def rename(t,f,e):
    """the type of the pair with the roots exchanged (f) and the two other contexts exchanged (e); also the map of the context names"""
    c,ed,n=t
    if c==(0,0): pi=(0,2,1) if e else (0,1,2)
    else: assert not e; pi=(1,0,2) if f else (0,1,2)
    m=[None]*3
    for a in range(3): l,r,b=n[a]; m[pi[a]]=(r,l,b) if f else (l,r,b)
    return (c,ed,tuple(m)),pi
def symmetries(t): return [(f,e) for f in (0,1) for e in ((0,1) if t[0]==(0,0) else (0,))]
if __name__=='__main__':
    from bench import Model
    M=Model(); T=enumerate_types(); S=set(T); assert all(rename(t,f,e)[0] in S for t in T for f,e in symmetries(t))
    clos={rename(t,f,e)[0] for t in M.reps for f,e in symmetries(t)}
    print('own list',len(S),'types with named contexts and ordered roots; closure of the model list',len(clos),'equal:',S==clos)
    orb={min(rename(t,f,e)[0] for f,e in symmetries(t)) for t in T}; print('orbits',len(orb),'names in the model',len(M.reps),'every orbit has exactly one name:',all(sum(rename(t,f,e)[0] in M.reps for f,e in set((f,e) for f,e in symmetries(t)))>0 for t in orb) and len(orb)==len(M.reps))
    print('missing in the model',sorted(S-clos)[:5],'extra in the model',sorted(clos-S)[:5])
    auto=[t for t in M.reps if any(rename(t,f,e)[0]==t for f,e in symmetries(t) if (f,e)!=(0,0))]; print('types with a nontrivial automorphism',len(auto))
