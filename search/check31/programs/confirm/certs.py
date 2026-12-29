"""Own exact check of the dual certificates that exclude the two cubic and six quartic pairs of tens (third context split into events)."""
import json,itertools
from fractions import Fraction as Fr
D='../tens/'
def psd(M):
    """exact: symmetric elimination, allows zero pivots only with zero rows"""
    M=[r[:] for r in M]; n=len(M); live=list(range(n))
    while live:
        k=next((i for i in live if M[i][i]!=0),None)
        if k is None: return all(M[i][j]==0 for i in live for j in live)
        if M[k][k]<0: return False
        live.remove(k)
        for i in live:
            if M[i][k]!=0:
                f=M[i][k]/M[k][k]
                for j in live: M[i][j]-=f*M[k][j]
    return True
def conv(x):
    if isinstance(x,str): return Fr(x)
    if isinstance(x,(list,tuple)): return [conv(y) for y in x]
    return Fr(x)
for fn in ('t3_two_cert.json','t3_six_cert.json'):
    for name,it in json.load(open(D+fn)).items():
        rows=[int(x) for x in it['rows'].split()]; q=Fr(1,10000)
        L=[[Fr(x)*q/2 for x in r] for r in it['L2']]; al,be,la=([Fr(x)*q for x in it[k]] for k in ('al','be','la'))
        H=[[(m>>j)&1 for j in range(10)] for m in rows]; adj=[[False]*20 for _ in range(20)]
        for i in range(10):
            for j in range(10):
                if H[i][j]: adj[i][10+j]=adj[10+j][i]=True
        assert all(L[i][j]==L[j][i] for i in range(20) for j in range(20)); okL=psd(L)
        okE=all(2*L[i][j]==la[i]+la[j] for i in range(20) for j in range(i) if adj[i][j])
        sets=set()
        for m in range(1024):
            S=[i for i in range(10) if m>>i&1]; T=[j for j in range(10) if not any(H[i][j] for i in S)]; S2=[i for i in range(10) if not any(H[i][j] for j in T)]; sets.add((tuple(S2),tuple(T)))
        g=lambda x,y:(al[x] if y<10 else be[x])
        okI=all(psd([[L[x][y]-(g(x,y)+g(y,x))/2 for y in I] for x in I]) for I in [list(S)+[10+j for j in T] for S,T in sets])
        br=max(L[x][x]+la[x]-al[x]-be[x] for x in range(20)); deg={sum(r) for r in H}|{sum(H[i][j] for i in range(10)) for j in range(10)}
        print(name,'degree',deg,'L>=0',okL,'edges',okE,'closed independent sets',len(sets),okI,'largest bracket',float(br),br<0)
