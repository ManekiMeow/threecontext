"""Direct evaluation of the witnesses of every row of edge_commutator.py and rootwords.py on a configuration.
Own code: only cfg.F (inner products <f_i|f_j>), cfg.adj and cfg.ctx are used. Vectors are coefficient vectors over the thirty unit events
g_i = f_i/sqrt(p_i) (phases such that <g_i|psi> = sqrt(p_i) > 0), the inner product is x^* H y with H_ij = <g_i|g_j>.
Everything is an average (weight 1/60) over the six orders (A,B,C) of the contexts and the ten events g of A.

witness(cfg) returns a dictionary  key -> value  (number or matrix); the keys are
  ('68',d,h) ('107',d) ('120',d) ('134',d) ('83',d,n,part) ('84',part) ('139',i,part) for edge_commutator.py
  ('word',d,u) for every reduced word u of length at most 6 (average of Re <g|u|g>)
  ('gram',d) ('F',d) ('tr',d,context) ('nb',d) ('163',d,side) ('164',d,side) ('167',d,side) ('169',d,side,part) ('176',d,part) ('219',d) for rootwords.py"""
import numpy as np
from itertools import permutations
from collections import defaultdict
W3=['']+['b','c']+['ab','cb','ac','bc']+['bab','cab','acb','bcb','bac','cac','abc','cbc']
W2=W3[:7]
def reduced(n):
    """all words over a,b,c without equal neighbours, first and last letter not a, length at most n"""
    out=['']; cur=['b','c']; k=1
    while k<=n:
        out+=[w for w in cur if w[0]!='a']; cur=[x+w for w in cur for x in 'abc' if x!=w[0]]; k+=1
    return out
WORDS6=reduced(6)
def lagrange(c,r,H):
    """sum over y<y' of || conj(c_y') r_y - conj(c_y) r_y' ||^2 for the columns r_y: a sum of squares equal to |c|^2 sum |r_y|^2 - |sum c_y r_y|^2"""
    if FAST: return lagrange2(c,c,r,H)
    s=0
    for y in range(len(c)):
        for z in range(y):
            v=np.conj(c[z])*r[:,y]-np.conj(c[y])*r[:,z]; s+=np.real(np.vdot(v,H@v))
    return s
FAST=False
def lagrange2(c,e,r,H):
    """the polarised form for two coefficient vectors c, e (real part)"""
    if FAST: g=r.conj().T@H@r; return np.real(np.vdot(c,e)*np.trace(g)-c.conj()@g@e)                # the same number by Lagrange's identity
    s=0
    for y in range(len(c)):
        for z in range(y):
            v=np.conj(c[z])*r[:,y]-np.conj(c[y])*r[:,z]; w=np.conj(e[z])*r[:,y]-np.conj(e[y])*r[:,z]; s+=np.real(np.vdot(v,H@w))
    return s
def witness(cfg,full=True):
    F=np.array(cfg.F); adj=np.array(cfg.adj,bool); ctx=[list(c) for c in cfg.ctx]; n=len(F); p=np.real(np.diag(F)); s=np.sqrt(p); H=F/np.outer(s,s); I=np.eye(n,dtype=complex)
    col=np.zeros(n,int)
    for a,c in enumerate(ctx): col[c]=a
    D=[np.diag((col==a).astype(float)) for a in range(3)]; P=[D[a]@H for a in range(3)]; psi=np.where(col==0,s,0).astype(complex)       # psi = sum over a context of sqrt(p_j) g_j
    for a in (1,2): assert abs(H@(np.where(col==a,s,0)-psi)).max()<1e-10       # the same vector from every context
    for i in range(n):
        for j in range(n):
            if i!=j and not adj[i,j]: assert abs(H[i,j])<1e-12
    FF=P[0]+P[1]+P[2]; T=(2*FF-3*I)@(2*FF-3*I); PSI=np.outer(psi,(H@psi).conj()); E4=T-9*PSI       # 4E^2 = (2F-3)^2 - 9 psi psi*
    R2=2*FF-3*I-3*PSI                                                                             # 2E = (2F-3)(1-psi psi*) ; psi is in its kernel
    out=defaultdict(float); ip=lambda x,y:np.vdot(x,H@y); deg=lambda i,a:int(adj[i,ctx[a]].sum()); w=1/60
    gram=lambda V,Q=None:np.real(np.array(V).conj()@H@(np.array(V).T if Q is None else Q@np.array(V).T))
    for perm in permutations(range(3)):
        A,B,C=[ctx[a] for a in perm]; PA,PB,PC=[P[a] for a in perm]; L=dict(a=PA,b=PB,c=PC)
        for i in A:
            d=(deg(i,perm[1]),deg(i,perm[2])); e=d[::-1]; g=I[:,i]; sg=s[i]*psi
            vec={'':g}
            def act(u):
                if u not in vec: vec[u]=L[u[0]]@act(u[1:])
                return vec[u]
            u,v,z,ww=act('b'),act('c'),act('cb'),act('bc'); U,V=u-act('ab'),v-act('ac'); NB=[j for j in B if adj[i,j]]; NC=[j for j in C if adj[i,j]]
            # ---------------------------------------------------------------- edge_commutator.py
            cc=lambda j,x:(H[j,:]@x)                                          # <g_j|x>
            for j in B:
                if adj[i,j]:
                    h=(deg(j,perm[0]),deg(j,perm[2])); c=np.array([cc(j,x) for x in (g,sg,U,V,z)]); out['68',d,h]=out['68',d,h]+10*w*np.real(np.outer(c.conj(),c))
                    for t,x in enumerate((U,V,z)): out['83',d,t,'edges']+=10*w*np.real(np.conj(cc(j,g))*cc(j,x))
                else: c=np.array([cc(j,x) for x in (ww,sg,U,V,z)]); out['120',d]=out['120',d]+10*w*np.real(np.outer(c.conj(),c))
            R=I.copy()
            for j in NB+NC: R=R-np.outer(I[:,j],H[j,:])
            if d<=e: out['107',d]=out['107',d]+10*w*gram([R@x for x in (g,sg,U,V,z,ww)])
            out['134',d]=out['134',d]+10*w*gram([x-PB@x for x in (g,v,U,V,z)])
            out['83',d,0,'rest']+=10*w*np.real(ip(u,U)); out['83',d,1,'rest']+=10*w*np.real(ip(u,V)); out['83',d,2,'rest']+=10*w*np.real(ip(z,z))
            out['84','left']+=10*w*np.real(ip(act('ab'),z)); out['84','right']+=10*w*np.real(ip(z,ww))
            for t,x in enumerate((ww,sg,U)):
                for j in B:
                    if not adj[i,j]: out['139',t,'V+z']+=10*w*np.real(np.conj(cc(j,x))*(cc(j,V)+cc(j,z))); out['139',t,'w']+=10*w*np.real(np.conj(cc(j,x))*cc(j,ww))
            # ---------------------------------------------------------------- rootwords.py
            for x in WORDS6: out['word',d,x]+=w*np.real(ip(g,act(x)))
            if d<=e:
                off=lambda x:x-psi*ip(psi,x)                                 # component orthogonal to psi
                out['gram',d]=out['gram',d]+10*w*gram([off(act(x)) for x in W3])
                out['F',d]=out['F',d]+200*w*gram([off(act(x)) for x in W2],41/20*I-FF)
                for name,X,M in (('a',A,['','ab','ac']),('b',B,['b','bc']),('c',C,['c','cb'])):
                    r=R2[:,X]; m=np.zeros((len(M),len(M))); K=[]
                    for x in M: k=np.array([cc(j,act(x)) for j in X]); assert abs(H@(act(x)-I[:,X]@k)).max()<1e-9; K.append(k-s[X]*(s[X]@k))       # coefficients in the context, without psi
                    for a in range(len(M)):
                        for b in range(a+1): m[a,b]=m[b,a]=lagrange2(K[a],K[b],r,H)
                    out['tr',d,name]=out['tr',d,name]+10*w*m
                r=(2*FF-3*I)[:,NB+NC]; K=[np.array([cc(j,x) for j in NB+NC]) for x in (u,v)]; m=np.array([[lagrange2(a,b,r,H) for b in K] for a in K]); out['nb',d]=out['nb',d]+w*m
                for side,X,N,x,y in (('b',B,NB,u,ww),('c',C,NC,v,z)):
                    k=np.array([cc(j,x) for j in N]); out['163',d,side]+=w*lagrange(k,(2*FF-3*I)[:,N],H); out['167',d,side]+=10*w*lagrange(k,R2[:,N],H)
                    N2=[j for j in X if j not in N]; k=np.array([cc(j,y) for j in N2]); assert abs(H@(y-I[:,N2]@k)).max()<1e-9; out['164',d,side]+=w*lagrange(k,(2*FF-3*I)[:,N2],H)
                    q=L[side]; out['169',d,side,'left']+=10*w*np.real(ip(g,E4@(PA@(q@g)))); out['169',d,side,'partners']+=10*w*sum(np.real(ip(g,q@I[:,j])*ip(I[:,j],E4@g)) for j in A if j!=i); out['169',d,side,'root']+=10*w*(1-9*p[i])*np.real(ip(g,q@g))
                out['176',d,'left']+=100*w*np.real(ip(E4@g,PA@(E4@g))); out['176',d,'partners']+=100*w*sum(abs(ip(I[:,j],E4@g))**2 for j in A if j!=i); out['176',d,'root']+=100*w*(1-9*p[i])**2
                # vectors of line 219: b g, c g, cb g, bc g projected onto the other events of A, and for each class of partners the vector with coordinates 10 sqrt(p_i p_k)
                cl=defaultdict(list)
                for k in A:
                    if k==i: continue
                    f=[]; 
                    for X in (B,C):
                        both=sum(adj[i,y] and adj[k,y] for y in X); own=sum(adj[i,y] and not adj[k,y] for y in X); f.append((min(int(both),2),bool(own==0)))
                    cl[(f[0][0],f[1][0]),f[0][1],f[1][1]].append(k)
                X=[np.array([cc(k,x) if k!=i else 0 for k in A]) for x in (u,v,z,ww)]; out['219',d,'top']=out['219',d,'top']+w*np.real(np.array(X).conj()@np.array(X).T)
                for f,ks in cl.items():
                    y=np.array([10*s[i]*s[k] if k in ks else 0 for k in A]); out['219',d,f]=out['219',d,f]+w*np.array([np.real(np.vdot(x,y)) for x in X]+[np.vdot(y,y).real])
    return out
