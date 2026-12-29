"""Own enumeration of all pair types allowed by facts 2, 4, 6, 7, compared with the lists of the authors.
Nothing of elem.py, model.py, projections.py or filt.py is used here; only the variable numbers of the stored model (names.pkl) and the two lists of numbers.

A pair type of an ordered pair (i,j), i in context 0, j in context t (t=0: same context, t=1: another one):
   name = ((0,t), ((0,1),) if i~j else (), ((l0,r0,m0),(l1,r1,m1),(l2,r2,m2)))
   lX, rX, mX = number of events of context X other than i,j that are adjacent to i only, to j only, to both.
Everything that is used:
   Z(s,t)   'there may be s events of one context and t of another without any edge between them':  s=0 or t=0 or s+t<=9 or {s,t}={1,9}.
            [fact 6: s events see more than s for 2<=s<=8, at least s for s=1,9; ten events see ten.  The s events see at most 10-t, the t events at most 10-s.]
   leaf     an event with exactly one neighbour in some other context, at most one per context (fact 4)"""
import sys,pickle
from itertools import product
SCR='/tmp/claude-0/s/787916103361/scratchpad'
R10=range(11)
def Z(s,t,strict=set(range(2,9))):
    """zero rectangle s x t between two contexts possible?"""
    if s==0 or t==0: return True
    # s events see at most 10-t events, t events see at most 10-s
    need=lambda k:10 if k==10 else k+(k in strict)
    return 10-t>=need(s) and 10-s>=need(t)
def same(strict=set(range(2,9)),three=True):
    """i,j in A.  cells of B and C: l,r,m"""
    out=[]
    cells=[(l,r,m) for l in R10 for r in R10 for m in R10 if l+r+m<=10 and l+m>=1 and r+m>=1]       # every event has a neighbour in every other context
    for b in cells:
        for c in cells:
            # maximality: b in B adjacent to i only has, being nonadjacent to j, a common neighbour with j in C; that one is not adjacent to i (triangle), so it is adjacent to j only; and conversely
            if (b[0]>0)!=(c[1]>0) or (b[1]>0)!=(c[0]>0): continue
            # path of length three: i-b-c-j with b adjacent to i only, c adjacent to j only, or the other order of the contexts
            if not (b[0] and c[1] or b[1] and c[0]): continue
            # two events see at least three (s=2)
            if 2 in strict and three and (sum(b)<3 or sum(c)<3): continue
            if sum(b)<2 or sum(c)<2: continue
            # zero rectangles between B and C: N_B(i)xN_C(i), N_B(j)xN_C(j), common_B x (N_C(i) u N_C(j)), (N_B(i) u N_B(j)) x common_C
            if not (Z(b[0]+b[2],c[0]+c[2],strict) and Z(b[1]+b[2],c[1]+c[2],strict) and Z(b[2],sum(c),strict) and Z(sum(b),c[2],strict)): continue
            # at most one leaf in a context
            if min(b[0]+b[2],c[0]+c[2])==1 and min(b[1]+b[2],c[1]+c[2])==1: continue
            # (1,1) is impossible: see REPORT, uses fact 4 and maximality
            if (b[0]+b[2],c[0]+c[2])==(1,1) or (b[1]+b[2],c[1]+c[2])==(1,1): continue
            out.append(((0,0),(),((0,0,0),b,c)))
    return out
def cross(strict=set(range(2,9))):
    """i in A, j in B, nonadjacent"""
    out=[]
    for a in range(1,10):               # neighbours of j in A, i is not one of them
        for b in range(1,10):           # neighbours of i in B, j is not one of them
            for l in R10:
                for r in R10:
                    for m in range(1,11):            # maximality: a common neighbour in C
                        if l+r+m>10: continue
                        if not (Z(b,l+m,strict) and Z(a,r+m,strict)): continue          # N_B(i) x N_C(i),  N_A(j) x N_C(j)
                        if (b,l+m)==(1,1) or (a,r+m)==(1,1): continue
                        out.append(((0,1),(),((0,a,0),(b,0,0),(l,r,m))))
    return out
def edge(strict=set(range(2,9))):
    """i in A, j in B, adjacent; a,b count the other neighbours"""
    out=[]
    for a in range(0,10):
        for b in range(0,10):
            for l in range(1,11):
                for r in range(1,11):
                    if l+r>10: continue                   # N_C(i), N_C(j) disjoint
                    if not (Z(b+1,l,strict) and Z(a+1,r,strict)): continue
                    if (b+1,l)==(1,1) or (a+1,r)==(1,1): continue
                    if a==b==0: continue                  # each the only neighbour of the other: p_i<p_j<p_i (fact 4)
                    if (a==0 or b==0) and l+r!=10: continue      # leaf: its neighbours in C are the non-neighbours of its only neighbour (maximality)
                    out.append(((0,1),((0,1),),((0,a,0),(b,0,0),(l,r,0))))
    return out
def flip(q):
    """the same pair with the roles of i and j exchanged"""
    (_,t),e,n=q; f=[(r,l,m) for l,r,m in n]
    return ((0,t),e,tuple(f) if t==0 else (f[1],f[0],f[2]))
def swap(q):
    """the same pair with the names of the two contexts exchanged that contain neither i nor j (t=0 only)"""
    (_,t),e,n=q; assert t==0; return ((0,0),e,(n[0],n[2],n[1]))
def orbit(q):
    return {q,flip(q),swap(q),swap(flip(q))} if q[0][1]==0 else {q,flip(q)}
def degrees(q):
    (_,t),e,n=q; k=int(bool(e))
    if t==0: return (n[1][0]+n[1][2],n[2][0]+n[2][2]),(n[1][1]+n[1][2],n[2][1]+n[2][2])
    return (n[1][0]+k,n[2][0]+n[2][2]),(n[0][1]+k,n[2][1]+n[2][2])
def every(strict=set(range(2,9)),**kw): return same(strict,**kw)+cross(strict)+edge(strict)
def leaf(q): return 1 in degrees(q)[0]+degrees(q)[1]
if __name__=='__main__':
    names=pickle.load(open(SCR+'/review/rows/names.pkl','rb')); ids=names['ids']; num={q[0]:i for q,i in ids.items() if isinstance(q,tuple) and len(q)==2 and q[1]=='r' and isinstance(q[0],tuple)}
    print('types of the stored model (frequencies):',len(num)); assert set(num)==set(names['reps'])
    inv={i:q for q,i in num.items()}; read=lambda f:{int(x) for x in open(SCR+'/elem/'+f).read().split()}
    # every orbit of names holds exactly one variable of the model
    owner={}
    for q in num:
        for w in orbit(q): assert w not in owner,('two variables for one type',q,w); owner[w]=q
    print('names covered by these',len(owner))
    T=every(); O={frozenset(orbit(q)) for q in T}; print('my list: names',len(T),'types up to symmetry',len(O),{k:len({frozenset(orbit(q)) for q in f()}) for k,f in (('same',same),('nonadjacent',cross),('adjacent',edge))})
    assert all(w in set(T) for o in O for w in o),'my conditions are not symmetric'
    miss=[q for q in T if q not in owner]; print('allowed by me but without a variable in the model:',len(miss),miss[:5])
    mine={num[owner[q]] for q in T if q in owner}
    for f,sel in (('keep_two_mid_three.txt',lambda q:True),('keep_noleaf.txt',lambda q:not leaf(q))):
        K=read(f); L={num[owner[q]] for q in T if q in owner and sel(q)}; print(f,len(K),'mine',len(L),'missing in theirs',len(L-K),'extra in theirs',len(K-L),[inv[i] for i in sorted(L-K)[:5]],[inv[i] for i in sorted(K-L)[:5]])
    for name,st in (('none',set()),('3,7 left out',{2,8,4,5,6}),('4,5,6 left out',{2,8,3,7}),('3..7 left out',{2,8})):
        U=every(st); print('strict sizes',sorted(st),'(%s)'%name,'types',len({frozenset(orbit(q)) for q in U}),'of these without variable',len({frozenset(orbit(q)) for q in U if q not in owner}))
    K=read('keep_none.txt'); U={num[owner[q]] for q in every(set()) if q in owner}; print('keep_none.txt',len(K),'mine without strictness',len(U),len(U-K),len(K-U),[inv[i] for i in sorted(K-U)[:5]])
