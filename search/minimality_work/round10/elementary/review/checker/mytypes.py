"""Own list of the pair types that can occur, from the graph facts only (section B of conditions.txt, facts 2, 4, 6, 7).  No code of the authors is imported.
A pair type is (colours, edges, counts): first root i in context 0, second root j in context 0 or 1; counts[a]=(l,r,m) = number of further events of context a that are
adjacent to i only, to j only, to both.   Case 'leaf': nothing assumed.  Case 'noleaf': no event has exactly one neighbour in another context."""
import pickle
R='/tmp/claude-0/s/787916103361/scratchpad/review/rows/'
def degrees(k):
    """((degree of i in context 1, in context 2), (degree of j in the two contexts different from its own, in increasing order))"""
    (c,edge,n)=k; h=1 if edge else 0
    if c==(0,0): return (n[1][0]+n[1][2],n[2][0]+n[2][2]),(n[1][1]+n[1][2],n[2][1]+n[2][2])
    return (n[1][0]+n[1][2]+h,n[2][0]+n[2][2]),(n[0][1]+n[0][2]+h,n[2][1]+n[2][2])
def leaf(d): return min(d)==1
def occurs(k,case,extra=True):
    """False only if the facts exclude the type.  extra=False: only the conditions that also the authors use for their list (filt.ok, Elem.possible)."""
    c,edge,n=k; d,e=degrees(k); no=case=='noleaf'
    def fits(m,u):
        """m events of one context have all their neighbours in some other context among u events there: possible?
        |N(S)|>=|S|, and |N(S)|>|S| for 2<=|S|<=8 (fact 6).  Without leaves also for |S|=1 (two neighbours) and |S|=9 (an event outside N(S) would have one neighbour)"""
        strict=2<=m<=8 or no and extra and m in (1,9); return m==0 or m+strict<=u
    single=lambda d:d[0]>=1 and d[1]>=1 and fits(d[0],10-d[1]) and fits(d[1],10-d[0])       # the neighbours of an event in B and in C are not joined
    if not single(d) or not single(e) or d==(1,1) or e==(1,1): return False
    if no and (leaf(d) or leaf(e)): return False
    if extra and any(sorted(x)==[1,2] for x in (d,e)): return False                         # (R1)
    if any(sum(x)+sum(1 for q in c if q==a)>10 for a,x in enumerate(n)): return False
    if c==(0,0):
        if n[0]!=(0,0,0): return False                             # events of one context are orthogonal
        if leaf(d) and leaf(e): return False                       # fact 4: at most one event with a single neighbour in a context
        (l1,r1,m1),(l2,r2,m2)=n[1],n[2]
        if bool(l1)!=bool(r2) or bool(r1)!=bool(l2): return False  # maximality, both directions
        if not(l1 or r1): return False                             # otherwise twins (fact 2)
        for (l,r,m),(a,b,q) in ((n[1],n[2]),(n[2],n[1])):
            if not fits(2,l+r+m): return False                     # the two roots have more than two neighbours together
            if not fits(m,10-(a+b+q)): return False                # common neighbours avoid all neighbours of both roots in the third context
            if not fits(l+r+m,10-q): return False                  # all neighbours avoid the common neighbours in the third context
        return True
    assert n[0][0]==n[0][2]==n[1][1]==n[1][2]==0
    l,r,m=n[2]
    if edge:
        if m: return False                                         # no triangle
        if d[0]==e[0]==1: return False                             # each is the only neighbour of the other: p_i=p_j, contradicts fact 4
        if d[0]==1 and e[1]!=10-d[1]: return False                 # maximality: events of C not adjacent to i are adjacent to its only neighbour j
        if e[0]==1 and d[1]!=10-e[1]: return False
        if extra and d==e==(9,1): return False                     # (R2)
        return True
    if not m: return False                                         # maximality: non-adjacent events of different contexts have a common neighbour
    if extra:
        if d[1]==e[1]==1 and 9 in (d[0],e[0]): return False        # (R3)
        if d==(1,9) and leaf(e) or e==(1,9) and leaf(d): return False   # (R4)
    return fits(m,10-d[0]) and fits(m,10-e[0]) and fits(d[0],10-m) and fits(e[0],10-m)
def images(k):
    """types of the same pair after exchanging the roles of the roots and/or the names of the two contexts not fixed: equal frequencies (average over all orders)"""
    c,edge,n=k; swap=lambda x:(x[1],x[0],x[2])
    if c==(0,0): f=lambda n:(n[0],n[2],n[1]); g=lambda n:tuple(swap(x) for x in n); return {(c,edge,h) for h in (n,f(n),g(n),f(g(n)))}
    return {k,(c,edge,(swap(n[1]),swap(n[0]),swap(n[2])))}
def all_types():
    T=[(l,r,m) for l in range(11) for r in range(11-l) for m in range(11-l-r)]
    for a in T:
        for b in T: yield (0,0),(),((0,0,0),a,b)
    for edge in ((),((0,1),)):
        for x in range(10):
            for y in range(10):
                for t in T: yield (0,1),edge,((0,x,0),(y,0,0),t)
def load():
    n=pickle.load(open(R+'names.pkl','rb')); return n['ids']
def frequencies(ids):
    """{variable: name of its pair type}, and {name of any pair type of the same orbit: variable}"""
    f={v:q[0] for q,v in ids.items() if isinstance(q[0],tuple) and q[1:]==('r',)}; w={}
    for v,k in f.items():
        for q in images(k): assert q not in w; w[q]=v              # one variable for every orbit
    return f,w
if __name__=='__main__':
    ids=load(); f,where=frequencies(ids); print('frequency variables of the model',len(f)); everything=list(all_types())
    for case,file in (('leaf','keep_two_mid_three.txt'),('noleaf','keep_noleaf.txt')):
        L={int(x) for x in open('/tmp/claude-0/s/787916103361/scratchpad/elem/'+file).read().split()}
        for extra in (False,True):
            allowed={k for k in everything if occurs(k,case,extra)}; assert all(images(k)<=allowed for k in allowed); missing=[k for k in allowed if k not in where]; K={where[k] for k in allowed if k in where}
            print(case,'with' if extra else 'without','the rules R1-R4 and (6): names',len(allowed),'types up to symmetry',len(K),'possible types without a variable',len(missing),'' if extra else '; list of the authors %d, equal %s'%(len(L),K==L))
