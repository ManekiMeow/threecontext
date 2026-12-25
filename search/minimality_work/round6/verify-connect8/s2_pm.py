"""Referee session 2: C8-PM-AUTO.  (PM)/(PM') on genuine realizations: twisted split of H33 at u and one X-line v through u, <m_u|m_v> = -t (nu_X = t^2).
Own code for the overlap signs and the per-pair excess  c Re(..)(..) - [3/4+(nu-1/4)Re(conj r r')] ; agent's excess = s_a s_a' times this."""
import os, warnings; warnings.filterwarnings("ignore"); os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np, sys
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"s2_mix.py")).read().split("cnt=0\nfor t in range(60)")[0]; sys.argv=[sys.argv[0]]
ns={"__name__":"m"}; exec(compile(src,"lib","exec"),ns); V0,psi0,I0,G0,D0,u,NC=(ns[k] for k in ("V0","psi0","I0","G0","D0","u","NC"))
def real(t,au,ac):
    v=NC[0]; bu=np.sqrt(1-au*au); bc=np.sqrt(1-ac*ac); mu=np.zeros(D0+2,complex); mv=mu.copy(); mu[D0]=1; mv[D0]=t; mv[D0+1]=np.sqrt(1-t*t); cols=[]; ctx=[]
    for p in range(V0.shape[1]):
        g=np.concatenate([V0[:,p],[0,0]]); new=[au*g+bu*mu,-bu*g+au*mu] if p==u else [ac*g+bc*mv,-bc*g+ac*mv] if p==v else [g]
        for z in new: cols.append(z*np.sign((z.conj()@np.concatenate([psi0,[0,0]])).real)); ctx.append([k for k in range(3) if p in I0[k]][0])
    return np.column_stack(cols),np.concatenate([psi0,[0,0]]),ctx
def analyse(V,psi,ctx,m=2):
    I=[[i for i,k in enumerate(ctx) if k==q] for q in range(3)]; G=V.conj().T@V; adj=abs(G)>1e-9; np.fill_diagonal(adj,False); s=(V.conj().T@psi).real; d=len(psi)
    tri=sum(int((adj[a,I[2]]&adj[b,I[2]]).sum()) for a in I[0] for b in I[1] if adj[a,b]); A,X=I[0],I[m]; Pi=[V[:,J]@V[:,J].conj().T for J in I]; E=sum(Pi)-1.5*np.eye(d)-1.5*np.outer(psi,psi.conj())
    _,sv,Vh=np.linalg.svd(E@V[:,A]); l=V[:,A]@Vh[0].conj(); l/=np.linalg.norm(l); nu=np.linalg.norm(Pi[m]@l)**2; neg=0; pm=0; ex=0; exa=0; pmp=0; orth=max(abs(G[np.ix_(J,J)]-np.eye(len(J))).max() for J in I)
    for x in X:
        N=[a for a in A if adj[a,x]]; neg+=sum(G[a,x].real<-1e-9 for a in N)
        for i,a in enumerate(N):
            for a2 in N[i+1:]:
                T=(G[a,x]*G[x,a2]).real; S=(V[:,a].conj()@Pi[m]@V[:,a2]).real; e=T-S
                if e>1e-9: pm+=1; exa=max(exa,e); ex=max(ex,e/(s[a]*s[a2]))
    return dict(tri=tri,orth="%.0e"%orth,rank=int((sv>1e-8).sum()),sizes=[len(J) for J in I],nu=round(nu,6),cmin=round(min(s)**2,5),neg=int(neg),PMviol=pm,exc_overlap=round(exa,4),exc_normalised=round(ex,3))
print("nu_X -> 0 with (PM) violated (genuine realizations (10,12,13)):")
for t in (.5,.3,.1,.03,.01): au=.97 if t>.05 else .999; ac=np.sqrt(1-au*au); au2=np.sqrt(1-au*au); print("  t=%.2f"%t,analyse(*real(t,au2,au)))
print("point-C blow-up (t=1):",analyse(*real(1.,.6,.8)),analyse(*real(-1.,.6,.8)))
