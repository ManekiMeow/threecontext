"""Witnesses for swapped.py, swapped_twice.py, pathcov.py, wedges.py, computed directly from cfg.F, cfg.p, cfg.adj, cfg.P, cfg.ctx (nothing from evalmodel.py or the model).

direct(cfg) returns a dict W: for every line a dict {class: value}, where the value is
  - for an equation: a tuple of the contributions of the groups of terms (each group is compared separately, and their sum must be 0),
  - for an inequality: the manifestly nonnegative expression of the REPORT (a sum of squares or of products of nonnegative factors),
  - for a Gram block: sum over the configuration of weight * Re(Gram matrix) of explicitly constructed vectors, plus a list describing rows of the block.
classify(row) recovers the class from the row, and value(row, W) the witness in the shape of the row.

Notation: (A,B,C) runs over the six orders of the contexts, t_i = 10 p_i, z_ij = |<g_i|g_j>|^2, X_ij = 10 <f_i|f_j>, P_j = |g_j><g_j|, S_X(i) = sum of f_y over the neighbours y of i in X.
All averages: (1/60) sum over orders and i in A; pairs carry the additional weight 1/9 (j in A) or 1/10 (j in B)."""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from itertools import permutations; from collections import defaultdict
from fractions import Fraction; from math import gcd
import numpy as np

def five(c,o):
    """class of an event with c neighbours in the context of the centre and o neighbours in the third context"""
    if c<=2: return 0
    if o<=2: return 1
    if c==3 and o==3: return 2
    return 3 if c==3 else 4
clip34=lambda x:3 if x<=3 else 4            # pooled degree of swapped.py: at most three / at least four
clip4=lambda x:x if x<=3 else 4             # pooled degree of pathcov.py, swapped_twice.py: 1,2,3, at least four

def capnum(d):
    """upper bound of t_i for the degree pair d from facts 1, 4, 5 of section B, own derivation: maximum of 10/(1/x+1/y+1/(1-x-y)) over (a-1)/9<=x<=a/9, (b-1)/9<=y<=b/9.
    The function is concave and increasing towards equal thirds; the maximum over the box is found by exact comparison over the candidates (corners, edges, interior)."""
    a,b=d; F=Fraction
    if min(d)==1 and max(d)<9: return F(2,5)
    lo=[F(a-1,9),F(b-1,9)]; hi=[F(a,9),F(b,9)]; best=F(0)
    cl=lambda v,k:min(max(v,lo[k]),hi[k])
    # alternate maximization converges for a concave function on a box; here at most a few rational steps are needed
    cand=[(x,y) for x in (lo[0],hi[0]) for y in (lo[1],hi[1])]+[(x,cl((1-x)/2,1)) for x in (lo[0],hi[0])]+[(cl((1-y)/2,0),y) for y in (lo[1],hi[1])]+[(cl(F(1,3),0),cl(F(1,3),1))]
    for x,y in cand:
        if x>0 and y>0 and 1-x-y>0: best=max(best,10/(1/x+1/y+1/(1-x-y)))
    return best

def direct(cfg):
    F,p,adj,ctx=cfg.F,cfg.p,cfg.adj,cfg.ctx; n=30; t=10*p; Z=abs(F)**2/np.outer(p,p); X=10*F; I=np.eye(n,dtype=complex); W=defaultdict(dict)
    ip=lambda u,v:np.vdot(u,F@v); gram=lambda V:np.array([[np.real(ip(u,v)) for v in V] for u in V])
    def add(line,key,val):
        d=W[line]
        if key in d: d[key]=d[key]+val
        else: d[key]=val
    vec=lambda *a:np.array(a,float)
    for A_,B_,C_ in permutations(range(3)):
        A,B,C=ctx[A_],ctx[B_],ctx[C_]; PA,PB,PC=cfg.P[A_],cfg.P[B_],cfg.P[C_]; w=1/60
        deg=lambda v,Y:int(sum(adj[v,y] for y in Y))
        N=lambda v,Y:[y for y in Y if adj[v,y]]
        S=lambda v,Y:I[N(v,Y)].sum(0) if N(v,Y) else np.zeros(n,complex)
        DB={v:deg(v,B) for v in A+C}; DC={v:deg(v,C) for v in A+B}; DA={v:deg(v,A) for v in B+C}
        for i in A:
            d=(DB[i],DC[i]); SB,SC=S(i,B),S(i,C); fi=I[i]
            # ---------------- swapped.py, line 89: three totals
            # A: sum_{j in A} 10|<g_j|S_B(i)>|^2, the term j=i is t_i;  each group of terms separately
            add('E swapped.py:apply:89','A',w*vec(-t[i],                                                              # j=i: |<g_i|S_B(i)>|^2 = p_i
                sum(d[0]*t[i]*Z[i,j] for j in N(i,B)),                                                                 # energy of the edges, first root i, factor deg(i,B)
                sum(10*np.real(ip(I[j],PB@fi))*len(set(N(i,B))&set(N(j,B))) for j in A if j!=i),                       # pairs i,j in A
                -sum(10*abs(ip(I[j],SB))**2/p[j] for j in A if j!=i)))
            add('E swapped.py:apply:89','B',w*vec(-t[i],0,
                sum(10*np.real(ip(I[j],PC@fi))*len(set(N(i,C))&set(N(j,C))) for j in B if not adj[i,j]),
                -sum(10*np.real(np.conj(ip(I[j],SB))*ip(I[j],SC))/p[j] for j in A if j!=i)))
            add('E swapped.py:apply:89','C',w*vec(0,
                sum(d[1]*t[i]*Z[i,j] for j in N(i,B)),
                sum(10*np.real(ip(I[j],PC@fi))*len(set(N(i,B))&set(N(j,B))) for j in A if j!=i),
                -sum(10*abs(ip(I[j],SC))**2/p[j] for j in B)))
            # ---------------- swapped.py, classes of (i,j)
            for dest,J in ((0,A),(1,B)):
                Xc=(B,C)[dest]; SX=(SB,SC)[dest]
                for j in J:
                    if j==i: continue
                    o=(clip34(d[0]),clip34(d[1])); com=[set(N(i,Y))&set(N(j,Y)) for Y in ((B,C) if dest==0 else (C,))]; c=tuple(map(len,com))
                    h=(DB[j],DC[j]) if dest==0 else (0,DC[j]); k=h[dest]; m=c[0]
                    g=I[j]/np.sqrt(p[j]); Pj=lambda v:g*ip(g,v)
                    wp=w/(9+dest)
                    add('G swapped.py:apply:77',(dest,h,c,o),wp*10*gram([I[j],Pj(SB),Pj(SC)] if dest==0 else [I[j],Pj(SC),0*g]))
                    if k==m: add('E swapped.py:apply:83',(dest,h,c,o),wp*vec(10*abs(ip(g,SX))**2,-t[j]))
                    # Lagrange identity: sum_y |u_y|^2 - |sum_y u_y|^2/m = sum_{y<y'} |u_y-u_y'|^2/m
                    for line,Y in (('I swapped.py:apply:90',sorted(com[0])),('I swapped.py:apply:91',[y for y in N(j,Xc) if not adj[i,y]])):
                        u=[ip(g,I[y]) for y in Y]; add(line,(dest,h),w*10*sum(abs(a-b)**2 for r,a in enumerate(u) for b in u[:r])/max(1,len(u)))
            # ---------------- swapped_twice.py
            add('E swapped_twice.py:apply:43',0,w*vec(
                sum(10*np.real(ip(I[j],PC@fi))*len(set(N(i,B))&set(N(j,B))) for j in A if j!=i),
                sum(d[1]*t[i]*Z[i,j] for j in N(i,B)),
                -10*np.real(ip(PC@SB,PC@SB))))
            cls=defaultdict(lambda:np.zeros(n,complex))
            for j in C:
                if not adj[i,j]: cls[len(set(N(i,B))&set(N(j,B))),clip4(DB[j])]+=I[j]
            v0=[PC@SB,PC@(PB@fi)]
            W['G swapped_twice.py:apply:42'].setdefault(d,[]).append((w,v0,dict(cls)))
            # ---------------- pathcov.py, wedges.py: edges
            for j in N(i,B):
                e=(DA[j],DC[j]); x=X[i,j]; we=w/10
                add('I pathcov.py:apply:28',(d,e),we*t[j]*Z[i,j]*np.array([1.,t[i]]))                                   # to be combined with the cap: t_j z_ij (a - b t_i)
                add('G pathcov.py:apply:30',(d,e),we*np.array([[1,np.real(x)],[np.real(x),abs(x)**2]]))
                q=np.array([1,t[i],t[j],Z[i,j]]); add('G wedges.py:apply:57',(d,e),we*np.outer(q,q))
                add('I wedges.py:apply:60',(d,e,0),we*t[i]*(10-9*t[i])); add('I wedges.py:apply:60',(d,e,1),we*t[j]*(10-9*t[j]))
                add('I wedges.py:apply:63',(d,e),we*Z[i,j]*(1-Z[i,j]))
            NB,NC=N(i,B),N(i,C); xs=[X[i,j] for j in NB]
            add('I pathcov.py:apply:35',(d,0),w*sum(abs(a-b)**2 for r,a in enumerate(xs) for b in xs[:r]))              # Lagrange: d0 sum|x|^2-|sum x|^2, sum x = t_i
            add('I pathcov.py:apply:35',(d,1),w*np.array([1.,t[i]])*sum(abs(a-b)**2 for r,a in enumerate(xs) for b in xs[:r])/t[i])   # times (a-b t_i)/t_i
            # ---------------- pathcov.py: paths i - y - j, centre y in C (here y runs through the third context, i the first, j the second)
            for j in B:
                if adj[i,j]: continue
                K=[y for y in C if adj[i,y] and adj[j,y]]; l=sorted([(clip4(DB[i]),clip4(DC[i])),(clip4(DA[j]),clip4(DC[j]))]); key=(tuple(l),len(K))
                for y in K:
                    a,b=X[i,y],X[j,y]; V=np.array([[1,0,0],[np.real(a)+np.real(b),np.imag(a),np.imag(b)],[t[y],0,0]]); G=w*V@V.T
                    add('G pathcov.py:apply:63',key,G); add('G pathcov.py:apply:71','paths',G[1:,1:])
            # the same totals from the centre: centre = i, its neighbours in B and in C
            dB,dC=d; add('G pathcov.py:apply:71','centre',w*np.array([[dC*sum(abs(X[i,j])**2 for j in NB)+dB*sum(abs(X[i,j])**2 for j in NC)+2*t[i]**2,(dB+dC)*t[i]**2],[(dB+dC)*t[i]**2,dB*dC*t[i]**2]]))
            # ---------------- wedges.py: centre i
            zB,zC,sB=defaultdict(float),defaultdict(float),defaultdict(float)
            for j in NB: q=five(DA[j],DC[j]); zB[q]+=Z[i,j]; sB[q]+=Z[i,j]**2
            for j in NC: zC[five(DA[j],DB[j])]+=Z[i,j]
            qB,qC=sum(zB.values()),sum(zC.values()); L=range(5)
            add('E wedges.py:apply:70',d,w*vec(sum(t[i]**2 for j in NB),-d[0]*t[i]**2))
            add('E wedges.py:apply:82',(d,False),w*vec(qB**2,-sum(zB[a]*zB[b] for a in L for b in L)))
            add('E wedges.py:apply:82',(d,True),w*vec(qB*qC,-sum(zB[a]*zC[b] for a in L for b in L)))
            q=np.array([1,t[i]]+[zB[a] for a in L]+[zC[a] for a in L]); add('G wedges.py:apply:101',d,w*np.outer(q,q))
            for a in L:
                add('I wedges.py:apply:85',(d,a),w*zB[a]*(1-qB-qC))                                                     # Bessel: qB+qC <= 1
                r=[Z[i,j] for j in NB if five(DA[j],DC[j])==a]; add('I wedges.py:apply:90',(d,a),w*2*sum(x*y for s,x in enumerate(r) for y in r[:s]))
                for b in L: add('I wedges.py:apply:80',(d,a,b,False),w*zB[a]*zB[b]); add('I wedges.py:apply:80',(d,a,b,True),w*zB[a]*zC[b])
            # ---------------- wedges.py 130/132: endpoints i, j; centres y in the common neighbourhood
            for dest,J in ((0,A),(1,B)):
                Y=(B,C)[dest]
                for j in J:
                    if j==i: continue
                    K=[y for y in Y if adj[i,y] and adj[j,y]]; m=len(K)
                    if not m: continue
                    a=five(DB[i],DC[i]) if dest==0 else five(DC[i],DB[i]); b=five(DB[j],DC[j]) if dest==0 else five(DC[j],DA[j])
                    u=[F[j,y]*F[y,i]/(p[y]*np.sqrt(p[i]*p[j])) for y in K]                                              # <g_j|g_y><g_y|g_i>
                    routes=sum(Z[i,y]*Z[j,y] for y in K); add('I wedges.py:apply:132',(dest,a,b),w*sum(abs(r-s)**2 for q,r in enumerate(u) for s in u[:q])/m)
                    add('E wedges.py:apply:130',(dest,a,b),w*vec(routes,-abs(sum(u))**2/m)); add('max common',(dest,a,b),np.array([]))
                    W['m'].setdefault((dest,a,b),set()).add(m)
    return W
