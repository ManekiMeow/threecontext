"""The equations of this part sum over ALL types of pairs, so the list of types in the model must contain every type that can occur. Independent enumeration:
type = (dest, edge, d, e, m) as in symbolic.py. A type is kept unless it violates one of the necessary conditions below (each follows from section B).
Then the list is compared with the types that have variables in the model."""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review'); sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review/angles')
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): from symbolic import TYPES
from collections import Counter
# degrees (a,b) of an event towards the two other contexts: a,b >= 1 (its projection on psi is nonzero); a+b <= 10: the a neighbours in B have at least a neighbours in C (fact 6), none among the b;
# (1,1) impossible: with sole neighbours y in B, k in C, y not adjacent to k, <f_y|f_i>=p_i=<f_k|f_i>, hence p_i^2/(p_i p_y)+p_i^2/(p_i p_k)<=1; by fact 7 y has 9 neighbours in C, so (degree sum <=10) only i in A,
#   so f_y has the single overlap p_y=<f_i|f_y>=p_i, f_i=f_y, and then g_k, orthogonal to g_y, would be orthogonal to g_i: contradiction with <f_k|f_i>=p_i>0
DEG=[(a,b) for a in range(1,10) for b in range(1,10) if a+b<=10 and (a,b)!=(1,1)]
out=set(); why=Counter()
for d in DEG:
    for e in DEG:
        # two events i,j of A; per context X in (B,C): n_i private, n_j private, m common
        for m0 in range(0,min(d[0],e[0])+1):
            for m1 in range(0,min(d[1],e[1])+1):
                m=(m0,m1); un=[d[x]+e[x]-m[x] for x in (0,1)]
                pi=[d[x]-m[x] for x in (0,1)]; pj=[e[x]-m[x] for x in (0,1)]
                if max(un)>10: why['union larger than the context']+=1; continue
                if not (pi[0] and pj[1] or pj[0] and pi[1]): why['no path i-y-k-j (fact 2)']+=1; continue              # y in N(i) only, k in N(j) only
                if bool(pi[0])!=bool(pj[1]) or bool(pj[0])!=bool(pi[1]): why['maximality (fact 7)']+=1; continue        # a private B-neighbour y of i needs a common neighbour with j in C, private to j
                if min(d)==1 and min(e)==1: why['two leaves in one context (fact 4)']+=1; continue
                if min(un)<2: why['two events have two neighbours (fact 6)']+=1; continue
                if m[1]>10-un[0] or m[0]>10-un[1]: why['expansion of the common neighbours (fact 6)']+=1; continue       # neighbours in B of the common C-neighbours avoid N_B(i) and N_B(j)
                out.add((0,False,d,e,m))
        # i in A with d=(B,C), j in B with e=(A,C)
        for m0 in range(0,min(d[1],e[1])+1):
            if d[1]+e[1]-m0>10: continue
            if m0==0: continue                                                    # not adjacent: maximality gives a common neighbour (fact 7)
            if d[0]>9 or e[0]>9: continue                                         # j itself is not a neighbour of i
            if m0>10-max(d[0],e[0]): why['expansion, cross pair']+=1; continue     # the common neighbours in C avoid N_B(i) and N_A(j)
            out.add((1,False,d,e,(m0,)))
        if d[1]+e[1]<=10:                                                         # adjacent: disjoint neighbourhoods in C
            if d[0]==1 and e[0]==1: why['mutual leaves']+=1; continue              # f_i=f_j then; a path to other events would be missing (fact 2: connected)
            if d[0]==1 and e[1]!=10-d[1] or e[0]==1 and d[1]!=10-e[1]: why['leaf edge (fact 7)']+=1; continue
            out.add((1,True,d,e,(0,)))
T=set(TYPES); print('enumerated',len(out),'types of the model',len(T),'missing in the model',len(out-T),'only in the model',len(T-out)); print(sorted(out-T)[:5],sorted(T-out)[:5])
