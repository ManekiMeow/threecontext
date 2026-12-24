"""Checks for C8-FIFTY (omega_X > 1/50).
(1) constants with interval arithmetic / exact fractions;
(2) Radon spread bound V <= 9 sqrt2 for four planar points r_i, |r_i|^2 = 9u_i/(1-u_i), sum u <= 1 (random + adversarial);
(3) the n = 3 lemma: solutions of sum chi = 0 with pairwise v_i.v_j < 0 do not exist (random search);
(4) C8-UNC and C8-NEG on the rank-one eight-plane cases of rlz.py."""
import os, sys, warnings
warnings.filterwarnings("ignore"); os.environ.setdefault("OMP_NUM_THREADS","1")
import numpy as np
from mpmath import iv
iv.dps=30
print("== (1) constants")
w=iv.mpf(1)/50; W=9*iv.sqrt(2)/4; a=iv.mpf(1)/4-w
N=4000; g_ok=True; gmin=9
for k in range(N):
    p=iv.mpf([w.a*k/N,w.b*(k+1)/N]); g=(iv.mpf(9)/11)*a/(p+a)-iv.mpf(3)/4-W*(w-p); g_ok&=g.a>0; gmin=min(gmin,float(g.a))
print(" n>=4: (9/11)a/(p+a)-3/4-(9sqrt2/4)(1/50-p) > 0 on [0,1/50]:",g_ok," min >= %.5f"%gmin)
F2=11*w; sR=((3+iv.sqrt(27))/2)/(1-F2/2); Rst=2*sR**2
h_ok=True; hmin=9
for k in range(N):
    p=iv.mpf([w.a*k/N,w.b*(k+1)/N]); m=(iv.mpf(9)/11)*(1-p/(iv.mpf(6)/25+p/2))-iv.mpf(3)/4; h=m-((w-p)/4)*Rst*11*p; h_ok&=h.a>0; hmin=min(hmin,float(h.a))
print(" n=3: m(p)-D(p) R*(p) > 0:",h_ok," min >= %.5f ; R_i+R_j <= %.3f F^2"%(hmin,float(Rst.b)))
dl=iv.mpf(3)/11/(iv.mpf(1)/4+w); q=(dl**2+3*dl)/(9+dl**2*F2); print(" d/F >=",float(dl.a)," |chi| at Re v<=0 >= %.4f F^2 > 1/4: %s"%(float(q.a),q.a>0.25)," disc half-angle sin <= %.4f < 1/sqrt2: %s"%(float((iv.mpf(3)/2/(dl+iv.mpf(3)/2)).b),(iv.mpf(3)/2/(dl+iv.mpf(3)/2)).b<0.7071))
print("== (2) V <= 9 sqrt2 = %.4f"%(9*2**.5))
rng=np.random.default_rng(5)
def radon(r):
    M=np.array([r.real,r.imag,np.ones(4)]); lam=np.linalg.svd(M)[2][-1]; pos=lam>0
    if pos.all() or (~pos).all(): return None
    al=np.where(pos,lam,0); al/=al.sum(); be=np.where(~pos,-lam,0); be/=be.sum(); m=(al*r).sum(); m2=(be*r).sum(); assert abs(m-m2)<1e-7*(1+abs(m))
    R=abs(r)**2; return (al*R).sum()+(be*R).sum()-2*abs(m)**2
best=0; cnt=0
for t in range(120000):
    if t%2: u=rng.dirichlet(np.full(4,rng.choice([.15,.4,1.])))*rng.uniform(.8,1)
    else:
        e=10**rng.uniform(-5,-.3); q=rng.dirichlet([1,1,.05]); u=np.array([1-e,*(e*q)])
    u=np.clip(u,1e-14,1-1e-9); th=rng.uniform(0,2*np.pi,4) if rng.random()<.5 else rng.choice([0,np.pi],4)+rng.normal(0,.05,4)
    r=3*np.sqrt(u/(1-u))*np.exp(1j*th); V=radon(r)
    if V is not None: best=max(best,V); cnt+=1
print(" max V found %.4f over %d configurations; violation: %s"%(best,cnt,best>9*2**.5+1e-6))
v=lambda z,zi,zj,mu:(z-mu)*(zi+mu)+zj**2-mu**2
uI=rng.uniform(0,1,4000000); uJ=rng.uniform(0,1,4000000)*(1-uI); scale=10**rng.uniform(-6,0,4000000); uI*=scale; uJ*=scale; u1=1-uI-uJ
ok=(u1>=uI)&(u1>=uJ)&(u1<1); zt=lambda u:np.sqrt(u/(1-u)); z,zi,zj=zt(u1[ok]),zt(uI[ok]),zt(uJ[ok]); mu=np.clip((z-zi)/4,0,zj); print(" max of the bound v(mu*) (units of 9): %.6f <= sqrt2 = %.6f"%(v(z,zi,zj,mu).max(),2**.5))
print("== (3) n = 3 lemma, random search")
M=3000000; F=np.sqrt(rng.uniform(0,.22,M)); d=F*rng.uniform(float(dl.a),3.9/3*1.0+0.0,M)   # d/F between (3/11)/(.27) and 3c/A <= (3/9)/.23... sampled
def chi(r): return (3*F*r.real-abs(r)**2)/(9+abs(r)**2)
r=[F*4.7*np.sqrt(rng.uniform(0,1,M))*np.exp(1j*rng.uniform(0,2*np.pi,M)) for _ in range(3)]; vv=[x+d for x in r]
ob=(np.real(vv[0]*np.conj(vv[1]))<0)&(np.real(vv[0]*np.conj(vv[2]))<0)&(np.real(vv[1]*np.conj(vv[2]))<0)
S=(chi(r[0])+chi(r[1])+chi(r[2]))/F**2; print(" pairwise obtuse triples: %d ; max of sum chi / F^2 among them %.4f (must be < 0)"%(ob.sum(),S[ob].max()))
print("== (4) C8-UNC, C8-NEG on test cases")
sys.path.insert(0,'/home/user/threecontext/search/minimality_work/round3/verify-d20')
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases
wu=0; nu_=0; wn=9; nn=0; wf=0
for R in base_realizations()+extra_realizations()+split_realizations():
    R=fix_phases(R); Gm=R.V.conj().T@R.V; adj=np.abs(Gm)>1e-9; np.fill_diagonal(adj,False); cc=R.c; sq=np.sqrt(np.maximum(cc,0)); psi=R.psi; uu=1-9*cc
    for k in range(3):
        Al=list(R.I[k])
        if len(Al)!=10 or cc[Al].min()<1e-12: continue
        VA=R.V[:,Al]; U_,sv,vh=np.linalg.svd(R.E@VA)
        if (sv>1e-8).sum()!=1: continue
        l=VA@vh[0].conj(); l=l-psi*(psi.conj()@l); l/=np.linalg.norm(l); h=R.E@l; lam=l.conj()@VA
        for Xk in range(3):
            if Xk==k: continue
            Wk=3-k-Xk; Xs=list(R.I[Xk]); Ws=list(R.I[Wk])
            if cc[Xs].min()<1e-12: continue
            phi=2*(h.conj()@R.V[:,Xs])
            wf=max(wf,(abs(phi)**2-uu[Xs]).max())
            for i,a_ in enumerate(Al):
                for j,x in enumerate(Xs):
                    if not adj[a_,x] and not (adj[a_,Ws]&adj[x,Ws]).any(): wu=max(wu,abs(3*sq[a_]*sq[x]+np.conj(lam[i])*phi[j])); nu_+=1
                    if adj[a_,x] and Gm[a_,x].real<-1e-9: wn=min(wn,uu[a_]+uu[x]); nn+=1
print(" C8-UNC: max |3 s_a s_x + conj(lam_a) phi_x| = %.2e over %d uncovered pairs; C8-NEG: min u_a+u_x over %d negative edges = %.4f (>= 1/2); C8-F excess %.1e"%(wu,nu_,nn,wn,wf))
