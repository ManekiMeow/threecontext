"""Pair types allowed by facts 2, 4, 6, 7, enumerated here from the statements (nothing taken from Elem.possible / filt.ok), compared with the list used by the certificates.
A type: colours of the pair (i in context 0, j in context 0 or 1), adjacency, and for each context a the triple (only i, only j, both) of numbers of neighbours, i and j not counted.

Every condition is one of the following statements about sets M of events of one context and sets N of another one such that no element of M has a neighbour outside N ('M is confined to N'):
  exp(m,n):  m=0, or n>=m for m in {1,9,10}, or n>m for 2<=m<=8                       (fact 6)
The sets used, for an event x and contexts X,Y,Z (x in X):  N_Y(x) is confined to Z minus N_Z(x).  For two events i,j: common Z-neighbours are confined to Y minus (N_Y(i) u N_Y(j)), and conversely."""
import sys,itertools
def exp(m,n): return m==0 or (n>m if 2<=m<=8 else n>=m)
def degree_ok(a,b):
    """(neighbours in Y, neighbours in Z) of one event"""
    if a<1 or b<1 or not exp(a,10-b) or not exp(b,10-a): return False
    return (a,b)!=(1,1)       # x with single neighbours y,z: by fact 7 y has 9 neighbours in Z, so only x in X; but then p_x<p_y<p_x (fact 4)
def same_context():
    for b in triples(10):
        for z in triples(10):
            (bi,bj,bc),(zi,zj,zc)=b,z
            d,e=(bi+bc,zi+zc),(bj+bc,zj+zc)
            if not degree_ok(*d) or not degree_ok(*e): continue
            if min(d)==1 and min(e)==1: continue                         # fact 4: at most one leaf in a context
            if not ((bi and zj) or (bj and zi)): continue               # fact 2: a path i-Y-Z-j or i-Z-Y-j
            if (bi==0)!=(zj==0) or (bj==0)!=(zi==0): continue           # fact 7: N_Y(i) inside N_Y(j) iff N_Z(j) inside N_Z(i)
            U,V=sum(b),sum(z)
            if not exp(2,U) or not exp(2,V): continue                   # the pair i,j itself
            if not exp(zc,10-U) or not exp(U,10-zc) or not exp(bc,10-V) or not exp(V,10-bc): continue
            yield ((0,0),(),((0,0,0),b,z))
def triples(n): return [(a,b,c) for a in range(n+1) for b in range(n+1-a) for c in range(n+1-a-b)]
def different(edge):
    """i in context 0, j in context 1; d=(d_1(i),d_2(i)), e=(d_0(j),d_2(j))"""
    for d in itertools.product(range(1,10),repeat=2):
        for e in itertools.product(range(1,10),repeat=2):
            if not degree_ok(*d) or not degree_ok(*e): continue
            for m in range(0,min(d[1],e[1])+1):
                z=(d[1]-m,e[1]-m,m)
                if sum(z)>10: continue
                if edge:
                    if m: continue                                       # no triangle
                    if d[0]==1 and e[0]==1: continue                     # fact 4: p_i<p_j<p_i
                    if d[0]==1 and e[1]!=10-d[1] or e[0]==1 and d[1]!=10-e[1]: continue      # fact 7, leaf rule
                    yield ((0,1),((0,1),),((0,e[0]-1,0),(d[0]-1,0,0),z))
                else:
                    if not m: continue                                   # fact 7
                    if d[0]>9 or e[0]>9: continue                        # j is not a neighbour of i
                    if not exp(m,10-d[0]) or not exp(d[0],10-m) or not exp(m,10-e[0]) or not exp(e[0],10-m): continue
                    yield ((0,1),(),((0,e[0],0),(d[0],0,0),z))
def mine(): return set(same_context())|set(different(False))|set(different(True))
if __name__=='__main__':
    sys.path[:0]=['/tmp/claude-0/s/787916103361/scratchpad/review']; from bench import *; import filt
    M=Model(); print('names in the stored model',len(M.reps))
    def dd(k):
        c,edge,n=k; return [tuple(n[a][s]+n[a][2]+int(bool(edge) and c[1-s]==a) for a in range(3) if a!=c[s]) for s in (0,1)]
    used={k for k in M.reps if len(k)==3 and filt.ok(k,*dd(k),set(range(2,9)))}
    m=mine(); print('allowed by the facts (own enumeration)',len(m),' used by the certificates',len(used),' only mine',len(m-used),' only theirs',len(used-m)); print(sorted(m-used)[:5],sorted(used-m)[:5])
    leaf=lambda k:any(1 in x for x in dd(k)); print('without leaves',len({k for k in m if not leaf(k)}),len({k for k in used if not leaf(k)}))
    # orbits: exchange of i,j and of the two other contexts for pairs in one context; exchange of i,j for other pairs
    def orbit(k):
        c,edge,n=k; f=lambda t:(t[1],t[0],t[2])
        if c==(0,0): L=[n,(n[0],n[2],n[1]),(n[0],f(n[1]),f(n[2])),(n[0],f(n[2]),f(n[1]))]
        else: L=[n,(f(n[1]),f(n[0]),f(n[2]))]
        return min((c,edge,x) for x in L)
    a={orbit(k) for k in m}; b={orbit(k) for k in used}; assert len(b)==len(used); print('same orbits in both lists:',a==b)
    print('orbits: all',len({orbit(k) for k in m}),' without leaves',len({orbit(k) for k in m if not leaf(k)}))
