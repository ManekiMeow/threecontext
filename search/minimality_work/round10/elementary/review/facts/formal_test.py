"""Numerical test of the relations and of the certificate identities, computed from coefficient vectors and not from the relations.
1. every relation of gramspace.relations on genuine realizations (H33 and random splittings), for random sets of events;
2. the trace identities of notes 33 and 35 and the inequality identity of 33 on formal configurations with ten events per context whose graph really contains the tight set
   (right zeros and row sums, Gram matrix not positive), so that a wrong relation or a wrong entry of a certificate would show up."""
import json,random,re,numpy as np; from gramspace import *; from real import *
class Cfg:
    def __init__(s,ctx,F): s.ctx=ctx; s.F=np.array(F,complex); s.p=np.real(np.diag(s.F)); s.n=len(s.p); s.psi=np.zeros(s.n,complex); s.psi[ctx[0]]=1
    def proj(s,X,v): o=np.zeros(s.n,complex); w=s.F[X]@v; o[X]=w/s.p[X]; return o         # P_X v = sum_X f_i <f_i|v>/p_i on coefficient vectors
    def ip(s,u,v): return 9*np.real(np.vdot(u,s.F@v))
def vectors(c,ev,ctxs):
    """ev: name -> event, ctxs: name -> 'B'/'C'; contexts of c in the order A,B,C"""
    A,B,C=c.ctx; V={'psi':c.psi}
    for i,e in ev.items(): f=np.zeros(c.n,complex); f[e]=1; V['f',i]=f; V['P',i]=c.proj(A,f); V['T',i]=c.proj(B if ctxs[i]=='C' else C,f)
    return V
def val(c,V,form): return sum(float(k)*c.ip(*(lambda t:(V[t[0]],V[t[-1]]))(list(q))) for q,k in form.items())
rng=np.random.default_rng(5); random.seed(5); worst=0; cnt=0
base=h33()
for tr in range(20):
    R=blow(base,int(rng.integers(1,4)),rng); U,_=np.linalg.qr(rng.normal(size=(len(R[1]),)*2)+1j*rng.normal(size=(len(R[1]),)*2)); perm=list(rng.permutation(3)); c=Cfg([R[0][k] for k in perm],R[1]); ph=np.exp(2j*np.pi*rng.random(c.n))
    # random phases of the unit vectors do not change f_i; splitting vectors are generic, the overlaps stay real here
    S=abs(c.F)>1e-12; ev={k:int(rng.choice(c.ctx[1] if k<4 else c.ctx[2])) for k in range(8)}
    while len(set(ev.values()))<8: ev={k:int(rng.choice(c.ctx[1] if k<4 else c.ctx[2])) for k in range(8)}
    t={k:'B' if k<4 else 'C' for k in range(8)}; V=vectors(c,ev,t); edges=[(i,j) for i in range(4) for j in range(4,8) if S[ev[i],ev[j]]]
    for r in relations(t,edges): worst=max(worst,abs(val(c,V,r))); cnt+=1
print('relations on genuine realizations:',cnt,'tested, largest error %.1e'%worst)
def formal(conf,need,seed):
    """random triangle-free (10,10,10) graph in which the events of conf (event -> allowed B-neighbours) are confined; need: edges that must be present. A=0..9, B=10..19, C=20..29"""
    rnd=random.Random(seed); ctx=[list(range(10*k,10*k+10)) for k in range(3)]; col=lambda v:v//10
    while True:
        N=[0]*30; L=[(i,j) for i in range(30) for j in range(i+1,30) if col(i)!=col(j)]; rnd.shuffle(L)
        ok=lambda i,j:not (j in conf and col(i)==1 and i not in conf[j]) and not (i in conf and col(j)==1 and j not in conf[i])
        for i,j in [(min(e),max(e)) for e in need]+[e for e in L if ok(*e)]:
            if (min(i,j),max(i,j)) in ban: continue
            if not N[i]>>j&1 and not N[i]&N[j]: N[i]|=1<<j; N[j]|=1<<i
        a=np.array([[bool(N[i]>>j&1) for j in range(30)] for i in range(30)])
        if all(a[i,ctx[c]].any() for i in range(30) for c in range(3) if c!=col(i)):
            r=np.random.default_rng(rnd.randrange(10**9)); p=np.concatenate([(lambda x:x/x.sum())(1+.1*r.normal(size=10)) for _ in range(3)]); F=np.diag(p).astype(complex); good=True
            for A in range(3):
                for B in range(A):
                    I,J=np.nonzero(a[np.ix_(ctx[A],ctx[B])]); n=len(I); M=np.zeros((20,n)); M[I,range(n)]=1; M[10+J,range(n)]=1; b=np.concatenate([p[ctx[A]],p[ctx[B]]]); x=.03*(1+r.normal(size=n))+.03j*r.normal(size=n); x=x+np.linalg.lstsq(M,b-M@x,rcond=None)[0]
                    if abs(M@x-b).max()>1e-10: good=False
                    for i,j,v in zip(I,J,x): F[10*A+i,10*B+j]=v; F[10*B+j,10*A+i]=np.conj(v)
            if good: return Cfg(ctx,F),a
            # a tight set forces m(D)=m(U) in formal row sums only if the block is isolated; otherwise the row sums are solvable
# ---- note 33
t=open('/tmp/claude-0/s/787916103361/scratchpad/astra2/exclusions/33-two-hall.md').read(); b=t[t.index('```')+3:]; M2=np.array([[int(w) for w in l.split()] for l in b[:b.index('```')].strip().split('\n')],float)
ban=set(); w=0; d_=[]
for seed in range(20):
    x,y,bb,e=20,21,10,11; ban={(bb,x)}; c,a=formal({x:[bb,e],y:[bb,e]},[(e,x),(bb,y),(e,y)],seed); V=vectors(c,dict(x=x,y=y,b=bb,e=e),dict(x='C',y='C',b='B',e='B'))
    L=[V[k] for k in ('psi',('f','x'),('f','y'),('f','b'),('f','e'),('P','b'),('P','e'),('T','b'),('T','e'))]; G=np.array([[c.ip(u,v) for v in L] for u in L]); X=L[1]+L[2]; Y=L[3]+L[4]; d,u,cc=c.ip(X,X),c.ip(Y,Y),c.ip(c.proj(c.ctx[0],X),c.proj(c.ctx[0],Y)); rhs=135-120*d-8*u+32*cc
    H=(11*c.psi-2*Y)/4; s=0; f=lambda i:np.eye(30,dtype=complex)[i]
    for i in range(22,30): Vi=2*(c.proj(c.ctx[0],f(i))+c.proj(c.ctx[1],f(i)))-f(i); s+=c.ip(Vi-H/8,Vi-H/8)
    w=max(w,abs(np.trace(M2@G)-31*rhs)/abs(M2*G).sum(),abs(16*8*s+rhs)/abs(rhs))
print('note 33: 20 formal configurations with a tight pair, largest relative error of the two identities %.1e'%w)
# ---- note 35
D=json.load(open('/tmp/claude-0/s/787916103361/scratchpad/astra2/search/degree30/three_hall.json'))
for (L,bw,low),name in zip(D,('one contact','two contacts','')):
    M=np.zeros((22,22))
    for i,r in enumerate(low):
        for j,v in enumerate(r): M[i,j]=M[j,i]=v
    w=0; third=0
    for seed in range(20):
        E3={0:20,1:21,2:22,3:10,4:11,5:12,6:23}; six=[(10+j,20+i) for i in range(3) for j in range(3) if i!=j]; ban={(10+i,20+i) for i in range(3)}
        if name=='one contact': need=six+[(10,23)]; ban|={(11,23),(12,23)}
        else: need=six+[(10,23),(11,23)]
        c,a=formal({20+i:[10,11,12] for i in range(3)},need,seed+100); third+=a[12,23]; t={0:'C',1:'C',2:'C',6:'C',3:'B',4:'B',5:'B'}; V=vectors(c,E3,t); Lv=[V['psi']]+[V[k,i] for i in range(7) for k in 'fPT']; G=np.array([[c.ip(u,v) for v in Lv] for u in Lv])
        R=c.psi-sum(V['f',i] for i in (0,1,2,6)); A,B,C=c.ctx; rhs=L*(8*c.ip(c.proj(A,R),c.proj(B,R))-5*c.ip(R,R)); conf=max(abs(c.ip(V['f',i],V['f',i])-sum(c.ip(V['f',i],V['f',j]) for j in (3,4,5))) for i in range(3)); w=max(w,conf,abs(np.trace(M@G)-rhs)/abs(M*G).sum())
        m=6; s=sum(c.ip(v,v) for v in [2*(c.proj(A,f)+c.proj(B,f))-f for f in [np.eye(30,dtype=complex)[i] for i in range(24,30)]]); w=max(w,abs(s-c.ip(R,R)))
    print('note 35,',name,': 20 formal configurations, largest error %.1e'%w,' (row 6 sees the third column in',third,'of them)')
