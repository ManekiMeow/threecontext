"""the exact maximization of the caps, shared by exact.py and own2.py"""
from fractions import Fraction as Q; from itertools import product
lo=lambda a:Q(a-1,9); hi=lambda a:Q(a,9)
def best(a,b):
    """the maximizer: x=y=z=1/3 clipped; for given clipped sets the rest shares equally (concave symmetric function, all partial derivatives (h/x)^2)"""
    B=[(lo(a),hi(a)),(lo(b),hi(b)),(Q(0),Q(1))]; val=None
    for st in product((0,1,2),repeat=3):       # 0 lower end, 1 upper end, 2 free
        fix=[None if s==2 else B[i][s] for i,s in enumerate(st)]; free=[i for i in range(3) if fix[i] is None]; rest=1-sum(x for x in fix if x is not None)
        if not free:
            if rest: continue
            pt=fix
        else: pt=[rest/len(free) if x is None else x for x in fix]
        if any(not l<=x<=h for x,(l,h) in zip(pt,B)) or min(pt)<=0: continue
        v=1/sum(1/x for x in pt)
        if val is None or v>val[0]: val=(v,pt)
    v,pt=val; g=[(v/x)**2 for x in pt]           # supporting plane: h(q) <= sum g_i q_i ; maximize over the box and x+y+z=1 (a linear program with one equation: greedy)
    top=max(sum(gi*q for gi,q in zip(g,p)) for p in corners(B)); assert top==v,(a,b,top,v); return v
def corners(B):
    for i in range(3):
        o=[j for j in range(3) if j!=i]
        for s in product((0,1),repeat=2):
            p=[None]*3
            for j,t in zip(o,s): p[j]=B[j][t]
            p[i]=1-p[o[0]]-p[o[1]]
            if B[i][0]<=p[i]<=B[i][1]: yield p
