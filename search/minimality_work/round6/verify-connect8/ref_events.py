"""Referee: independent event-level tests of the C8 lemmas on the test realizations of rlz.py (own code: everything is computed from
the event vectors V, the contexts and psi; the projectors are rebuilt here and the agent's helper quantities are not used).
Rank-one eight-plane pairs (A,X): (T2), edge formula, C1, (F), C8-RPM (complex), C8-TWO, C8-BUDGET, C8-TS, C8-NEG, C8-RIGID-type facts,
the two halves of C8-UNC; general realizations: the uncovered-pair identity <g_a|E|g_x> = -(3/2)s_a s_x."""
import os, sys, warnings
warnings.filterwarnings("ignore"); os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
sys.path.insert(0,'/home/user/threecontext/search/minimality_work/round3/verify-d20')
from rlz import base_realizations, extra_realizations, split_realizations, blow, split, fix_phases, edges_between, h33, blowup
W={}; N={}
def rec(k,v):
    v=float(v); W[k]=max(W.get(k,-np.inf),v); N[k]=N.get(k,0)+1
extra=[]
H=h33(); rng=np.random.default_rng(3)
# more complex blow-ups and splits with random complex coefficients (A = the 9 points + 1)
for t in range(4):
    E=edges_between(H,0,1+t%2); (u,v)=E[int(rng.integers(len(E)))]
    al=rng.uniform(.2,.9)*np.exp(1j*rng.uniform(0,6.28)); ga=rng.uniform(.2,.9)*np.exp(1j*rng.uniform(0,6.28))
    extra.append(blow(H,u,v,al,ga,ph=(np.exp(1j*rng.uniform(0,6.28)),np.exp(1j*rng.uniform(0,6.28))),name="ref complex blow %d"%t))
    extra.append(split(H,H.I[0][int(rng.integers(9))],rng.uniform(.2,.9),name="ref point split %d"%t))
for t in range(2):
    pc=extra[2*t]; E=edges_between(pc,1,2); (u,v)=E[int(rng.integers(len(E)))]
    extra.append(blow(pc,u,v,rng.uniform(.3,.9)*np.exp(1j*rng.uniform(0,6.28)),rng.uniform(.3,.9),name="ref blow + BC blow %d"%t))
cases=[]; gen_unc=0
for R in base_realizations()+extra_realizations()+split_realizations()+extra:
    V=np.array(R.V); psi=np.array(R.psi); I=[list(x) for x in R.I]; ov=V.conj().T@psi
    ph=np.where(abs(ov)>1e-12,ov/np.maximum(abs(ov),1e-300),1); V=V*ph[None,:]; s=(V.conj().T@psi).real; c=s**2; d=V.shape[0]
    Pi=[V[:,I[k]]@V[:,I[k]].conj().T for k in range(3)]; P=np.outer(psi,psi.conj()); F=sum(Pi); E=F-1.5*np.eye(d)-1.5*P
    G=V.conj().T@V; adj=abs(G)>1e-9; np.fill_diagonal(adj,False); u=1-9*c
    for k in range(3):       # general uncovered pairs
        for m in range(3):
            if m==k: continue
            w3=I[3-k-m]
            if k<m:
                for a in I[k]:
                    for x in I[m]:
                        if not adj[a,x] and not (adj[a,w3]&adj[x,w3]).any() and c[a]>1e-12 and c[x]>1e-12:
                            rec("UNC step 1, all realizations: |<g_a|E|g_x>+(3/2)s_a s_x|",abs(V[:,a].conj()@E@V[:,x]+1.5*s[a]*s[x])); gen_unc+=1
    for k in range(3):
        A=I[k]
        if len(A)!=10 or c[A].min()<1e-12: continue
        VA=V[:,A]; EA=E@VA; U_,sv,Vh=np.linalg.svd(EA)
        if (sv>1e-8).sum()!=1: continue
        l=VA@Vh[0].conj(); l=l/np.linalg.norm(l); h=E@l; lam=l.conj()@VA
        rec("(T1) Eg_a = lam_a h",abs(EA-np.outer(h,lam)).max()); rec("|lam_a|^2=u_a",abs(abs(lam)**2-u[A]).max()); rec("<l|psi>=0",abs(l.conj()@psi))
        r=lam/s[A]
        for m in range(3):
            if m==k: continue
            X=I[m]; WW=I[3-k-m]
            if c[X].min()<1e-12: continue
            PX=Pi[m]; PW=Pi[3-k-m]; nu=np.linalg.norm(PX@l)**2; v2=2*PX@h; om=np.linalg.norm(v2)**2; w=2*PX@PW@l
            rec("v2 = v1 + w_X",np.linalg.norm(v2-PX@l-w))
            K0=(PX-PW)@l; Usp=VA-np.outer(psi,psi.conj()@VA)-np.outer(l,l.conj()@VA); kap=Usp.conj().T@K0
            eight=np.linalg.norm(kap)<1e-8
            if not eight: print("NOT eight planes:",R.name); continue
            phi=v2.conj()@V[:,X]; f=phi/s[X]; cases.append((R.name,len(X),round(nu,4),round(om,4),bool(abs(np.imag(G)).max()>1e-6)))
            Vt=V[:,A].conj().T@PX@V[:,A]; T2=.75*np.outer(s[A],s[A])+(nu-.25)*np.outer(lam.conj(),lam); np.fill_diagonal(T2,0); Vt0=Vt.copy(); np.fill_diagonal(Vt0,0)
            rec("(T2) entries",abs(Vt0-T2).max()); rec("sum|phi|^2 = nu+|w|^2",abs((abs(phi)**2).sum()-nu-np.linalg.norm(w)**2)); rec("omega = 4|Pi_X E l|^2",abs(om-4*np.linalg.norm(PX@E@l)**2))
            # y-frame
            y=np.vstack([3*s[A],lam]); rec("frame sum y y^* = diag(9,1)",abs(y@y.conj().T-np.diag([9,1])).max())
            M=np.diag([1/12,nu-.25]); YY=y.conj().T@M@y; np.fill_diagonal(YY,0); rec("(T2) = y_a^* M y_a'",abs(YY-Vt0).max())
            PR=np.eye(d)-P-U_[:,:0]@U_[:,:0].conj().T
            # tail projector: complement of psi + eight planes = complement of span(psi, U, (Pi_X-Pi_W)U)
            q1,s1,_=np.linalg.svd(Usp,full_matrices=False); Ub=q1[:,s1>1e-8]; pl=np.column_stack([psi[:,None],Ub,(PX-PW)@Ub]); qq,ss,_=np.linalg.svd(pl,full_matrices=False); qq=qq[:,ss>1e-8]
            rec("dim(psi+planes)=17",abs(qq.shape[1]-17)); PRm=np.eye(d)-qq@qq.conj().T; rec("R reduces Pi_X",abs(PRm@PX-PX@PRm).max())
            for j,x in enumerate(X):
                Nx=[i for i in range(10) if adj[A[i],x]]; n=len(Nx); U=u[[A[i] for i in Nx]].sum()
                for i in Nx:
                    rec("edge formula",abs(G[A[i],x]-(3*s[A[i]]*s[x]+np.conj(lam[i])*phi[j])))
                    if (3+np.conj(r[i])*f[j]).real<=0: rec("C8-NEG: 1/2-(u_a+u_x)",.5-u[A[i]]-u[x]); rec("C8-NEG product: (1-u_a)(1-u_x)-9u_a u_x",(1-u[A[i]])*(1-u[x])-9*u[A[i]]*u[x])
                rec("C8-TWO (C1)",abs(sum(c[A[i]]*(3+r[i]*np.conj(f[j])) for i in Nx)-1)); rec("C8-TWO (F)",abs(phi[j])**2-u[x])
                if n<=2: rec("C8-TWO n<=2: c-1/12",c[x]-1/12)
                rec("C8-BUDGET",4*c[x]*(n-3-U)*(1-U)-abs(w.conj()@V[:,x])**2); rec("C8-BUDGET identity",abs(c[x]*(n-3-U)-(np.conj(phi[j])*(w.conj()@V[:,x])-(1-U)*abs(phi[j])**2)))
                for i in Nx:
                    for i2 in Nx:
                        if i2==i: continue
                        z=np.conj(r[i])*f[j]; wq=np.conj(r[i2])*f[j]
                        L=c[x]*((3+z)*(3+np.conj(wq))).real; Rr=.75+(nu-.25)*(np.conj(r[i])*r[i2]).real+(om-abs(phi[j])**2)*abs(r[i]-r[i2])**2/4
                        rec("C8-RPM",L-Rr)
                for a in range(10):       # UNC step 2 on all pairs
                    rec("UNC step 2: <g_a|E|g_x> = conj(lam)phi/2",abs(V[:,A[a]].conj()@E@V[:,x]-np.conj(lam[a])*phi[j]/2))
                for j2,x2 in enumerate(X):
                    if j2==j: continue
                    tx=PRm@V[:,x]; tx2=PRm@V[:,x2]
                    lhs=V[:,x].conj()@Pi[k]@V[:,x2]; v1=PX@l
                    rec("TS identity",abs(lhs-(s[x]*s[x2]-(s[x]*s[x2]+tx.conj()@tx2)/4+(V[:,x].conj()@v1)*(v1.conj()@V[:,x2]))))
                    if not (adj[x,A]&adj[x2,A]).any(): rec("C8-TS: 3ss'/max(1,|4nu-1|)-|t||t'|",3*s[x]*s[x2]/max(1,abs(4*nu-1))-np.linalg.norm(tx)*np.linalg.norm(tx2))
print("eight-plane rank-one pairs (name,|X|,nu,omega,complex):"); [print("  ",z) for z in cases]
print("uncovered non-adjacent pairs in all realizations:",gen_unc)
for k,v in W.items(): print("  %-62s max %.2e  (%d)"%(k,v,N[k]))
