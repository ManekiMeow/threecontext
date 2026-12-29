"""Small exact linear algebra used by the scripts of this directory (Fractions / integers only).

ldl(M)           pivots of the LDL^T decomposition of a symmetric rational matrix (all > 0 iff positive definite)
Space            linear forms on the entries of a Gram matrix modulo a list of linear relations: every relation is a dict {name: coefficient} (= 0).
                 Space.reduce(form) gives the normal form; two forms agree on all Gram matrices that satisfy the relations iff the normal form of the difference is empty."""
from fractions import Fraction as Fr
def ldl(M):
    n=len(M); A=[[Fr(x) for x in r] for r in M]; assert all(A[i][j]==A[j][i] for i in range(n) for j in range(n)),'not symmetric'
    piv=[]
    for k in range(n):
        p=A[k][k]; piv.append(p)
        if p<=0: return piv
        for i in range(k+1,n):
            f=A[i][k]/p
            if f:
                for j in range(k,n): A[i][j]-=f*A[k][j]
    return piv
def posdef(M): p=ldl(M); return len(p)==len(M) and min(p)>0
class Space:
    def __init__(s,relations=()):
        s.rows={}                      # pivot name -> normalized row (pivot coefficient 1), fully reduced lazily
        for r in relations: s.add(r)
    def reduce(s,f):
        f={k:Fr(v) for k,v in f.items() if v}; again=True
        while again:
            again=False
            for k in list(f):
                if k in s.rows and f.get(k):
                    c=f[k]
                    for q,v in s.rows[k].items():
                        w=f.get(q,0)-c*v
                        if w: f[q]=w
                        else: f.pop(q,None)
                    again=True
        return f
    def add(s,r):
        f=s.reduce(r)
        if not f: return
        k=min(f,key=repr); c=f[k]; row={q:v/c for q,v in f.items()}
        for q in list(s.rows):
            c=s.rows[q].get(k)
            if c:
                for a,v in row.items():
                    w=s.rows[q].get(a,0)-c*v
                    if w: s.rows[q][a]=w
                    else: s.rows[q].pop(a,None)
        s.rows[k]=row
def add(*terms):
    """linear combination of forms: add((c1,f1),(c2,f2),...)"""
    out={}
    for c,f in terms:
        for k,v in f.items():
            w=out.get(k,0)+Fr(c)*v
            if w: out[k]=w
            else: out.pop(k,None)
    return out
