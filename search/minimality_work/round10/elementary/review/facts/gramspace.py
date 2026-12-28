"""Relations between the real inner products of psi, f_i, P f_i, T f_i for a list of events of two contexts B, C (P = projection onto the third context A, T f = projection
onto the other one of B, C), written down from the definitions only.

events: dict name -> 'B' or 'C';  edges: set of frozenset pairs that are adjacent;  free: set of pairs about which nothing is assumed;  all other B-C pairs are not adjacent.
Vectors: 'psi', ('f',i), ('P',i), ('T',i).  Entry names: frozenset of two vectors, or of one for a square.
The relations, each with its reason:
  [psi,v] = |f_i|^2 for v = f_i, P f_i, T f_i                      psi is fixed by all three projections and <psi|f_i> = p_i
  [f_i,f_j] = 0 for i != j in one context                         orthonormality
  [f_i,f_j] = 0 for non-adjacent i in B, j in C                    definition of the graph
  [f_i,P f_j] = [P f_i,P f_j]                                      P is a projection
  [f_i,T f_j] = [T f_i,T f_j]            i, j in one context       same projection T
  [f_i,T f_j] = [f_i,f_j]                i, j in different contexts: T f_j is the projection of f_j onto the context of i
  [P f_i,T f_i] = 0                                                a sum over triangles through i
  [P f_i,P f_j] = 0 for adjacent i, j                              a sum over common A-neighbours of i and j"""
from exact import Space
E=lambda u,v:frozenset((u,v))
def relations(events,edges,free=()):
    R=[]; f=lambda i:('f',i); P=lambda i:('P',i); T=lambda i:('T',i); ev=list(events)
    edges={frozenset(e) for e in edges}; free={frozenset(e) for e in free}
    for i in ev:
        for v in (f(i),P(i),T(i)): R.append({E('psi',v):1,E(f(i),f(i)):-1})
        R.append({E(P(i),T(i)):1})
        for j in ev:
            R.append(diff(E(f(i),P(j)),E(P(i),P(j))))
            if events[i]==events[j]:
                R.append(diff(E(f(i),T(j)),E(T(i),T(j))))
                if i!=j: R.append({E(f(i),f(j)):1})
            else:
                R.append(diff(E(f(i),T(j)),E(f(i),f(j)))); e=frozenset((i,j))
                if e in edges: R.append({E(P(i),P(j)):1})
                elif e not in free: R.append({E(f(i),f(j)):1})
    return R
def diff(a,b): return {} if a==b else {a:1,b:-1}
def ip(u,v):
    """inner product of two linear combinations of vectors, as a form"""
    out={}
    for a,x in u.items():
        for b,y in v.items(): k=E(a,b); out[k]=out.get(k,0)+x*y
    return {k:v for k,v in out.items() if v}
def comb(*t):
    out={}
    for c,u in t:
        for k,v in (u.items() if isinstance(u,dict) else [(u,1)]): out[k]=out.get(k,0)+c*v
    return {k:v for k,v in out.items() if v}
