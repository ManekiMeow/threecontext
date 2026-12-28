"""Own enumeration of the names of pairs, from the statements of Theorem 2 of the report 'types' written as zero rectangles, and a comparison with the names of the stored model.
A name is stored as in elem.py: (colours, edges, ((only i, only j, both) for the contexts 0, 1, 2))."""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *
from itertools import product
SC='/tmp/claude-0/s/787916103361/scratchpad/elem/'
def Z(s,t,strict=True):
    """a set of s events and a set of t events of two contexts without an edge between them can exist"""
    if s==0 or t==0: return True
    if s+t>10: return False
    return not strict or s+t<=9 or {s,t}=={1,9}
def names(strict=True):
    cells=[(l,r,m) for l in range(11) for r in range(11-l) for m in range(11-l-r)]
    out=set()
    for b in cells:                                             # i, j in A; b, c = numbers in B, C
        if b[0]+b[2]<1 or b[1]+b[2]<1: continue
        for c in cells:
            if c[0]+c[2]<1 or c[1]+c[2]<1: continue
            if (b[0]>0)!=(c[1]>0) or (b[1]>0)!=(c[0]>0) or not (b[0]*c[1] or b[1]*c[0]): continue
            if strict and (sum(b)<3 or sum(c)<3): continue
            di=(b[0]+b[2],c[0]+c[2]); dj=(b[1]+b[2],c[1]+c[2])
            if (1,1) in (di,dj) or min(di)==min(dj)==1: continue
            if not strict and (sum(b)<2 or sum(c)<2): continue
            if all(Z(*q,strict) for q in (di,dj,(b[2],sum(c)),(sum(b),c[2]))): out.add(((0,0),(),((0,0,0),b,c)))
    for a,b in product(range(1,10),repeat=2):                   # i in A, j in B: a = d_A(j), b = d_B(i)
        for l,r,m in cells:
            if m<1 or (b,l+m)==(1,1) or (a,r+m)==(1,1): continue
            if all(Z(*q,strict) for q in ((b,l+m),(a,r+m),(m,b),(m,a))): out.add(((0,1),(),((0,a,0),(b,0,0),(l,r,m))))
    for a,b in product(range(1,11),repeat=2):
        for l in range(1,10):
            for r in range(1,11-l):
                if a==b==1 or (b,l)==(1,1) or (a,r)==(1,1) or 1 in (a,b) and l+r!=10: continue
                if Z(b,l,strict) and Z(a,r,strict): out.add(((0,1),((0,1),),((0,a-1,0),(b-1,0,0),(l,r,0))))
    return out
def leaf(n):
    c,e,k=n; d=[tuple(k[x][i]+k[x][2]+int(bool(e) and c[1-i]==x) for x in range(3) if x!=c[i]) for i in (0,1)]
    return 1 in d[0]+d[1]
if __name__=='__main__':
    M=Model(); idx={k[0]:v for k,v in M.ids.items() if isinstance(k,tuple) and len(k)==2 and k[1]=='r'}; print('stored names of variables r:',len(idx))
    # representatives only carry the variable; build the orbits myself
    def orbit(n):
        c,e,k=n; f=lambda t:(t[1],t[0],t[2]); out=[n]
        if c==(0,0): out+= [(c,e,(k[0],k[2],k[1])),(c,e,tuple(map(f,k))),(c,e,(k[0],f(k[2]),f(k[1])))]
        else: out.append((c,e,(f(k[1]),f(k[0]),f(k[2]))))
        return out
    of={}
    for n,v in idx.items():
        for q in orbit(n): assert of.get(q,v)==v; of[q]=v
    for strict,file in ((True,'keep_two_mid_three.txt'),(False,None)):
        N=names(strict); V={of.get(n) for n in N}; print('strict' if strict else 'weak','names',len(N),'orbits',len(V),'not in the model',sum(n not in of for n in N))
        if strict:
            keep=set(map(int,open(SC+file).read().split())); print('same as the authors list:',V==keep,len(keep)); NL={of[n] for n in N if not leaf(n)}; k2=set(map(int,open(SC+'keep_noleaf.txt').read().split())); print('without leaves',len(NL),'same:',NL==k2)
            by=Counter((n[0],bool(n[1])) for n in N); print(dict(by))
        else: print('model names',len(of),'extra in model',len(set(of)-N))
