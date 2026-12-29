"""Extremes of simple common-neighbour statistics over genuine maximal triangle-free graphs with about as many edges as the relaxed point."""
import sys; from coarse import *
pool=[Gr([set(x) for x in g[5]]) for g in json.load(open('good.json')) if g[3]<=15]; bc=int.bit_count
def stats(g):
    n=g.n; two=one=z=0
    for X in range(3):
        B,C=[x for x in range(3) if x!=X]
        for i in range(10*X,10*X+10):
            for j in range(i+1,10*X+10):
                a,b=bc(n[i][B]&n[j][B]),bc(n[i][C]&n[j][C]); two+=a>1 or b>1; one+=a==1 and b==1; z+=a==b==0
    e=sum(bc(x) for r in n for x in r)//2; low=sum(min(bc(n[v][x]) for x in range(3) if x!=v//10)<=2 for v in range(30)); mn=min(bc(n[v][x]) for v in range(30) for x in range(3) if x!=v//10); mx=max(g.deg(v) for v in range(30))
    return two,one,z,e,low,mn,mx
def pen(s,lo,hi): two,one,z,e,low,mn,mx=s; return 3*max(0,lo-e)+3*max(0,e-hi)+3*max(0,2-mn)+3*max(0,mx-9)+2*max(0,low-15)+2*max(0,z-15)
