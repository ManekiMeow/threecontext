"""Witnesses for the lines of part "angles", computed directly from cfg.F, cfg.p, cfg.adj, cfg.P (nothing of the code under review is used here).

All averages are over the six orders (A,B,C) of the contexts and the ten events i of A (weight 1/60), or over ordered pairs i,j
(weight 1/540 for two distinct events of A, 1/600 for i in A, j in B).
Notation per root i:  t=10p_i, g=f_i/sqrt(p_i), NB,NC neighbours, qB=|P_B g|^2, qC=|P_C g|^2, mB=sum t over NB, mC=sum t over NC, d=(|NB|,|NC|)."""
import numpy as np
from itertools import permutations
from collections import defaultdict

def cap10(d):
    """caps of 10 p as (numerator, denominator), typed in from fact 5 and fact 4 and recomputed in caps.py"""
    a,b=sorted(d)
    if a==1: return (80,297) if b==9 else (2,5)
    return {(2,2):(25,27),(2,3):(40,39),(2,4):(28,27),(2,5):(40,39),(3,5):(200,189),(4,5):(40,39),(2,6):(25,27),(3,6):(25,27),(2,7):(20,27),(3,7):(2,3),(2,8):(14,27),(4,6):(50,69),(5,5):(20,27)}.get((a,b),(10,9))

def cls(d):
    """class of an end event in the four-cycle rows: d[0] = degree towards the centre, d[1] = the other degree"""
    if d[0]<=2: return 0
    if d[1]<=2: return 1
    if d==(3,3): return 2
    return 3 if d[0]==3 else 4

class Direct:
    def __init__(s,cfg):
        s.c=cfg; F=cfg.F; s.F=F; s.p=cfg.p; s.t=10*cfg.p; s.adj=cfg.adj; n=len(F); s.roots=[]; s.pairs=[]
        ip=lambda x,y: np.vdot(x,F@y); s.ip=ip
        psi=np.zeros(n,complex); psi[cfg.ctx[0]]=1; s.psi=psi          # sum of the f_i of the first context
        def proj(ctx,x):       # sum over y in ctx of g_y <g_y|x>
            z=np.zeros(n,complex); fx=F@x
            for y in ctx: z[y]=fx[y]/s.p[y]
            return z
        s.proj=proj
        for perm in permutations(range(3)):
            A,B,C=[cfg.ctx[a] for a in perm]
            deg=lambda x,Y:int(sum(s.adj[x,y] for y in Y))
            data={}
            for i in A:
                g=np.zeros(n,complex); g[i]=1/np.sqrt(s.p[i])
                NB=[y for y in B if s.adj[i,y]]; NC=[y for y in C if s.adj[i,y]]
                u,v=proj(B,g),proj(C,g)
                R=dict(i=i,perm=perm,d=(len(NB),len(NC)),t=s.t[i],p=s.p[i],g=g,u=u,v=v,A=A,B=B,C=C,NB=NB,NC=NC,
                       qB=sum(abs(F[y,i])**2/(s.p[y]*s.p[i]) for y in NB),qC=sum(abs(F[y,i])**2/(s.p[y]*s.p[i]) for y in NC),
                       mB=sum(s.t[y] for y in NB),mC=sum(s.t[y] for y in NC))
                R['Pu']=proj(C,u); R['Pv']=proj(B,v)              # P_C P_B g and P_B P_C g
                s.roots.append(R); data[i]=R
            for dest,J in ((0,A),(1,B)):
                for i in A:
                    for j in J:
                        if i==j: continue
                        other=(B,C) if dest==0 else (A,C)
                        e=tuple(deg(j,Y) for Y in other)
                        X=(B,C) if dest==0 else (C,)
                        T=[[y for y in Y if s.adj[i,y] and s.adj[j,y]] for Y in X]
                        beta=[sum(F[j,y]*F[y,i]/s.p[y] for y in Y)/np.sqrt(s.p[i]*s.p[j]) for Y in T]      # <g_j|P_X|g_i>, only common neighbours
                        s.pairs.append(dict(dest=dest,i=i,j=j,d=data[i]['d'],e=e,T=T,m=tuple(map(len,T)),beta=beta,edge=bool(s.adj[i,j]),w=1/540 if dest==0 else 1/600,ti=s.t[i],tj=s.t[j],perm=perm))
        s.byd=defaultdict(list)
        for R in s.roots: s.byd[R['d']].append(R)
        s.bytype=defaultdict(list)
        for P in s.pairs: s.bytype[P['dest'],P['edge'],P['d'],P['e'],P['m']].append(P)
    def E(s,d,f):
        """average over roots with degrees d (value zero for the others)"""
        out=0
        for R in s.byd.get(d,()): out=out+f(R)/60
        return out
    def gram(s,V):
        V=np.array(V); return np.real(V.conj()@s.F@V.T)
    def pairavg(s,typ,f):
        return sum((P['w']*f(P) for P in s.bytype.get(typ,())),0.0)
