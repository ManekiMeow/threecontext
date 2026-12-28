"""Direct values of all rows of the part, computed from the thirty events alone: G_ij=<g_i|g_j>, u_i=<psi|g_i>=sqrt(p_i), the graph, and nothing else (no variable of the model).
Every value is computed from the WITNESS of REPORT.md: explicit vectors for Gram blocks, products of nonnegative factors for inequalities.
A vector is given by its coefficients: x = sum_k c_k g_k + c_30 psi; inner products with the bordered Gram matrix W of (g_1..g_30, psi)."""
import numpy as np
from itertools import permutations; from collections import defaultdict
CAPT={(2,2):(25,27),(2,3):(40,39),(2,4):(28,27),(2,5):(40,39),(3,5):(200,189),(4,5):(40,39),(2,6):(25,27),(3,6):(25,27),(2,7):(20,27),(3,7):(2,3),(2,8):(14,27),(4,6):(50,69),(5,5):(20,27)}
def cap(d): a,b=sorted(d); return ((80,297) if b==9 else (2,5)) if a==1 else CAPT.get((a,b),(10,9))
SLOPE={2:(7,48),3:(27,169),4:(11,75),5:(20,169)}
class Dir:
    def __init__(s,cfg):
        s.ctx=[np.array(c) for c in cfg.ctx]; s.adj=cfg.adj; F=np.array(cfg.F); s.p=np.real(np.diag(F)); s.u=np.sqrt(s.p); s.t=10*s.p; s.dl=1-9*s.p; n=30; s.G=F/np.outer(s.u,s.u); G=s.G; assert abs(np.diag(G)-1).max()<1e-12
        s.W=np.zeros((31,31),complex); s.W[:30,:30]=G; s.W[30,:30]=s.u; s.W[:30,30]=s.u; s.W[30,30]=1
        uu=np.outer(s.u,s.u); G2=G@G; G3=G2@G
        for c in s.ctx: assert abs(G[:,c]@s.u[c]-s.u).max()<1e-10                                  # psi lies in every span: sum_k <g_i|g_k> u_k = u_i
        s.H=4*G3-12*G2+9*G-9*uu                                                                    # <g_i|4E^2|g_j>, E=F-3/2 off psi and 0 on psi
        s.S=2*G2-3*G-3*uu                                                                          # <g_i|2E|g_j>
        s.deg=np.array([[s.adj[i,c].sum() for c in s.ctx] for i in range(30)]); s.con=np.repeat([0,1,2],10)
    def ip(s,x,y): return np.vdot(x,s.W@y)
    def proj(s,X,x):
        """projection onto the span of context X"""
        o=np.zeros(31,complex); c=s.ctx[X]; o[c]=(s.W@x)[c]; return o
    def g(s,i): o=np.zeros(31,complex); o[i]=1; return o
    def off(s,x):
        """component orthogonal to psi"""
        y=x.copy(); y[30]-=(s.W@x)[30]; return y
    def gram(s,L): L=np.array(L); return np.real(L.conj()@s.W@L.T)
    def twoE(s,x):
        """coefficients of 2E x = (2F-3)(x - psi<psi|x>)"""
        y=s.off(x); z=sum(s.proj(X,y) for X in range(3)); return 2*z-3*y
    def roots(s):
        for A,B,C in permutations(range(3)):
            for i in s.ctx[A]: yield A,B,C,i,(int(s.deg[i,B]),int(s.deg[i,C]))
    def compute(s):
        O={k:defaultdict(float) for k in ('d43','d48','d51','d63','d70','d73','v32','v48','c46','c49','c69','c71','p26')}; M={k:{} for k in ('d52','d71','v49','v57','c47','c62','p18','p50')}
        def acc(n,k,m): m=np.array(m); M[n][k]=M[n].get(k,0)+m
        t,dl,G,H,S,adj,u=s.t,s.dl,s.G,s.H,s.S,s.adj,s.u; n60,n600,n540=1/60,1/600,1/540
        for A,B,C,i,d in s.roots():
            NB=[j for j in s.ctx[B] if adj[i,j]]; NC=[j for j in s.ctx[C] if adj[i,j]]; RB=[j for j in s.ctx[B] if not adj[i,j]]; a,b=cap(d); gi=s.g(i); ti=t[i]
            PB,PC=s.proj(B,gi),s.proj(C,gi); rho=gi-PB-PC; sig=s.g(30); sig[NB]-=u[NB]; sig[NC]-=u[NC]      # residuals of g_i and of psi after removing the span of all neighbours
            # edges with first end i
            for j in s.ctx[B]:
                if not adj[i,j]: continue
                h=(int(s.deg[j,A]),int(s.deg[j,C])); z=abs(G[i,j])**2; k=(d,h)
                O['d43'][d,h,0]+=(a-b*ti)*z*n600; O['d43'][d,h,1]+=(a-b*ti)*t[j]*n600
                if d[0]==2 and d[1] in SLOPE: K,L=SLOPE[d[1]]; O['d48'][k]+=9*L*b*z*(a/b-ti-K/L*(10/9-t[j]))*n600
                if d<=h:
                    c,f=cap(h); O['d51'][k]+=(a-b*ti)*(c-f*t[j])*n600; w=np.array([G[j,i],np.sqrt(ti*t[j])]); acc('d52',k,np.real(np.outer(w.conj(),w))*n600)
                    si,sj=s.twoE(gi),s.twoE(s.g(j)); g2=s.gram([si,sj]); e=s.ip(sj,si); O['p26'][k]+=100*(g2[0,0]*g2[1,1]-abs(e)**2)*n600; acc('p18',k,s.gram([np.sqrt(10*ti)*sj,np.sqrt(10*t[j])*si])*n600)
            O['d63'][d]+=(10-9*ti)*sum(10-9*t[j] for j in RB)*n60
            # sectors
            if d<=d[::-1]:
                r2=np.real(s.ip(rho,rho)); O['d70'][d]+=(a-b*ti)*r2*n60; acc('d71',d,s.gram([rho,-np.sqrt(10*ti)*sig])*n60); O['v32'][d]+=ti*(a-b*ti)*n60
                acc('v57',d,s.gram([ti*gi,PB,PC,rho])*n60)
                beta=[sum(u[j]*s.g(j) for j in NB),sum(u[j]*s.g(j) for j in NC),-sig]; alpha=[PB,PC,rho]; ks=(d[0],d[1],11-d[0]-d[1])
                for n,(al,be,k) in enumerate(zip(alpha,beta,ks)):
                    q=np.real(s.ip(al,al)); m=10*np.real(s.ip(be,be)); assert abs(s.ip(al,be)-u[i])<1e-10; L=10*k/9; m1=n
                    if d==d[::-1]: m1={0:0,1:0,2:1}[n]                                  # the two neighbour sectors are averaged into one row
                    w=n60/2 if d==d[::-1] and n<2 else n60
                    O['v48'][d,m1,k]+=9*(a-b*ti)*(L*q-ti)*w
                    # 9*{ (L-m) Gram(sqrt(t) alpha, sqrt(10) beta) on the first two places + (0,m,t,1)(0,m,t,1)^T + t(mq-t) e_1 e_1^T },  mq-t = 10(|al|^2|be|^2-<al|be>^2) >= 0
                    B4=np.zeros((4,4)); B4[:2,:2]=(L-m)*s.gram([np.sqrt(ti)*al,np.sqrt(10)*be]); x1=np.array([0,m,ti,1]); B4+=np.outer(x1,x1); B4[0,0]+=ti*10*(q*np.real(s.ip(be,be))-abs(s.ip(al,be))**2); acc('v49',(d,m1,k),9*w*B4)
            # partners in the same context
            for j in s.ctx[A]:
                if i==j: continue
                e=(int(s.deg[j,B]),int(s.deg[j,C])); com=(int((adj[i]&adj[j])[s.ctx[B]].sum()),int((adj[i]&adj[j])[s.ctx[C]].sum())); lab=min((tuple(sorted((d,e))),com),(tuple(sorted((d[::-1],e[::-1]))),com[::-1]))
                key=(lab,(d,e,com)); gj=s.g(j); vi,vj,uj=PC,s.proj(C,gj),s.proj(B,gj); tj=t[j]
                bB,bC=s.ip(gj,PB),s.ip(gj,PC); eps=H[j,i]
                O['c46'][key]+=100*(dl[i]*dl[j]-abs(eps)**2)*n540
                sc=np.array([np.sqrt(10*ti*tj)]+[np.sqrt(10)*x for x in (bB,bC,eps)]); acc('c62',key,np.real(np.outer(sc.conj(),sc))*n540)
                acc('c47',key,np.array([[10*ti*dl[j],10*np.sqrt(ti*tj)*np.real(eps)],[10*np.sqrt(ti*tj)*np.real(eps),10*tj*dl[i]]])*n540)
                for n,(X1,X2) in enumerate(((PB,vj),(PC,uj))):                          # <P_B f_i|P_C f_j> and <P_C f_i|P_B f_j>
                    # 16 - 90(p_i+p_j) + 540 Re<P f_i|P' f_j> = (16-c0) + lam(|Y1|^2+|Y2|^2)
                    fi,fj=u[i]*gi,u[j]*gj; ui,vv=u[i]*X1,u[j]*X2; vi_,uj_=(u[i]*PC,u[j]*uj) if n==0 else (u[i]*PB,u[j]*vj); psi=s.g(30)
                    Y1=S0*psi+8*(fi+fj)-1547/89*(ui+vv)-13*(vi_+uj_); Y2=5*(fi-fj)-533/89*(ui-vv)-13*(vi_-uj_)
                    O['c49'][key,n]+=(16-LAM*S0**2+LAM*np.real(s.ip(Y1,Y1)+s.ip(Y2,Y2)))*n540
            # pair_charge: the whole context Y, split into neighbours and the rest
            X=[rho,PB,PC]; X=[s.off(x) for x in X]; g3=s.gram(X); sx=np.array([s.W@s.twoE(x) for x in X])[:,:30]                  # sx[k,j] = <g_j|2E|x_k> = <2E g_j|x_k>
            for edge,L in ((1,NB),(0,RB)):
                v=sx[:,L]; acc('p50',(d,edge),100*(dl[L].sum()*g3-np.real(v.conj()@v.T))*n60)
        # global rows
        A,B,C=s.ctx; tri=0
        for a in A:
            for b in B: tri+=dl[a]*dl[b]*(2-(adj[a,b]+0.0)-adj[a,C]*1.0-adj[b,C]*1.0)@dl[C]
        O['d73']['all']=10*tri; O['c69']['all']=0.
        H2=0                                                                                      # sum over X, i in X of |(1-P_X) 4E^2 g_i|^2
        for X in range(3):
            for i in s.ctx[X]: y=s.twoE(s.twoE(s.g(i))); r=y-s.proj(X,y); H2+=np.real(s.ip(r,r))
        O['c71']['all']=10*H2
        return {**O,**M}
LAM=71289/70304; S0=1408009/354576        # LAM/89^2=9/70304, 89*S0=1408009/3984
KEY={('G','d19.py:apply:52'):'d52',('G','d19.py:apply:71'):'d71',('I','d19.py:apply:43'):'d43',('I','d19.py:apply:48'):'d48',('I','d19.py:apply:51'):'d51',('I','d19.py:apply:63'):'d63',('I','d19.py:apply:70'):'d70',('I','d19.py:apply:73'):'d73',
('G','variance19.py:apply:49'):'v49',('G','variance19.py:apply:57'):'v57',('I','variance19.py:apply:32'):'v32',('I','variance19.py:apply:48'):'v48',
('E','curvature.py:apply:69'):'c69',('G','curvature.py:apply:47'):'c47',('G','curvature.py:apply:62'):'c62',('I','curvature.py:apply:46'):'c46',('I','curvature.py:apply:49'):'c49',('I','curvature.py:apply:71'):'c71',
('G','pair_charge.py:add:18'):'p18',('G','pair_charge.py:grouped:50'):'p50',('I','pair_charge.py:profile:26'):'p26'}
