"""Referee session 2: NEW genuine GHZ test realizations with |A|=10, rank one, eight common trine planes and INTERMEDIATE nu_X, kappa_X != 0.
Construction: unnormalised vectors gh_x = <g_x|psi> g_x of realizations of one common triangle-free graph can be mixed: gh_x = (+)_i sqrt(t_i) gh_x^i,
psi = (+)_i sqrt(t_i) psi_i (convexity of the theta body).  Components: blow-ups of H33 at one point u with a B-line or a C-line through u (all other split lines
split trivially).  A = 8 rigid points + u', u''.  Some components are tuned so that <u'|v'> = 0 in every component -> uncovered non-adjacent A-X pairs (C8-UNC).
Tests every unconditional event-level lemma."""
import os, sys, warnings
warnings.filterwarnings("ignore"); os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
sys.path.insert(0,'/home/user/threecontext/search'); sys.path.insert(0,'/home/user/threecontext/search/minimality_work/round3/verify-d20')
from rlz import h33, fix_phases
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 1)
H=fix_phases(h33()); V0=np.array(H.V,complex); psi0=np.array(H.psi,complex); I0=[list(x) for x in H.I]; G0=V0.conj().T@V0; D0=V0.shape[0]
s0=(V0.conj().T@psi0).real; u=I0[0][0]; NB=[b for b in I0[1] if abs(G0[u,b])>1e-9]; NC=[c for c in I0[2] if abs(G0[u,c])>1e-9]
def ph(): return np.exp(1j*rng.uniform(0,2*np.pi))
def component(target,splitset,real=False,tuned=False,theta=None):
    """blow up edge u-target; split all other lines of splitset trivially; returns dict label->gh vector (common labels), psi"""
    lines=[x for x in splitset if x!=target]; D=D0+1+len(lines)
    def pad(v): return np.concatenate([v,np.zeros(D-D0,complex)])
    E=np.eye(D,dtype=complex); e=E[D0]; psi=pad(psi0); out={}
    q=(lambda:1.) if real else ph
    a=np.sqrt(rng.uniform(.1,.9)); b=np.sqrt(1-a*a)*q(); a=a*q(); gg=G0[u,target]
    if tuned:   # conj(a) c gg + conj(b) d = 0
        c=1/np.sqrt(1+abs(a*gg/b)**2); d=-c*np.conj(a)*gg/np.conj(b)
    else: c=np.sqrt(rng.uniform(.1,.9)); d=np.sqrt(1-c*c)*q()*rng.choice([-1,1]); c=c*q()
    gu,gt=pad(V0[:,u]),pad(V0[:,target])
    vec={(u,1):a*gu+b*e,(u,2):-np.conj(b)*gu+np.conj(a)*e,(target,1):c*gt+d*e,(target,2):-np.conj(d)*gt+np.conj(c)*e}
    for i,x in enumerate(lines):
        f=E[D0+1+i]; th=rng.uniform(.3,1.2); g=pad(V0[:,x]); vec[(x,1)]=np.cos(th)*g+np.sin(th)*f; vec[(x,2)]=-np.sin(th)*g+np.cos(th)*f
    for x in range(V0.shape[1]):
        if (x,1) not in vec: vec[(x,0)]=pad(V0[:,x])
    return {k:v*(v.conj()@psi) for k,v in vec.items()},psi
def mix(comps,ts):
    labels=sorted(comps[0][0]); assert all(sorted(c[0])==labels for c in comps)
    M=np.vstack([np.sqrt(t)*np.column_stack([c[0][k] for k in labels]) for c,t in zip(comps,ts)]); psi=np.concatenate([np.sqrt(t)*c[1] for c,t in zip(comps,ts)])
    U,sv,_=np.linalg.svd(np.column_stack([M,psi]),full_matrices=False); Q=U[:,sv>1e-10]; M=Q.conj().T@M; psi=Q.conj().T@psi
    V=M/np.linalg.norm(M,axis=0); ctx=[0 if k[0] in I0[0] else 1 if k[0] in I0[1] else 2 for k in labels]; return V,psi,ctx,labels
W={}
def rec(k,v): v=float(v); o=W.get(k,(-np.inf,0)); W[k]=(max(o[0],v),o[1]+1)
summary=[]
def test(V,psi,ctx,name):
    I=[[i for i,k in enumerate(ctx) if k==m] for m in range(3)]; G=V.conj().T@V; adj=abs(G)>1e-9; np.fill_diagonal(adj,False); s=(V.conj().T@psi); rec("s real positive",abs(s.imag).max()); s=s.real; c=s*s; uu=1-9*c; d=len(psi)
    for m in range(3): rec("contexts orthonormal",abs(G[np.ix_(I[m],I[m])]-np.eye(len(I[m]))).max()); rec("sum c = 1",abs(c[I[m]].sum()-1))
    tri=sum(int((adj[a,I[2]]&adj[b,I[2]]).sum()) for a in I[0] for b in I[1] if adj[a,b]); rec("triangles",tri); rec("min c>0: -min c",-c.min())
    Pi=[V[:,I[m]]@V[:,I[m]].conj().T for m in range(3)]; P=np.outer(psi,psi.conj()); E=sum(Pi)-1.5*np.eye(d)-1.5*P; A=I[0]; VA=V[:,A]
    rec("Lemma 1.1",abs(4*np.linalg.norm(E@V,axis=0)**2-uu).max())
    _,sv,Vh=np.linalg.svd(E@VA); rec("rank one",abs((sv>1e-8).sum()-1)); l=VA@Vh[0].conj(); l/=np.linalg.norm(l); l=l*ph(); h=E@l; lam=l.conj()@VA; r=lam/s[A]
    U_=VA-np.outer(psi,psi.conj()@VA)-np.outer(l,l.conj()@VA); 
    for m in (1,2):
        X=I[m]; Wc=I[3-m]; PX=Pi[m]; PW=Pi[3-m]; kv=np.linalg.norm(U_.conj().T@(PX-PW)@l); rec("kappa vector = 0 (eight planes)",kv)
        nu=np.linalg.norm(PX@l)**2; w=2*PX@PW@l; k2=np.linalg.norm(w)**2; v2=2*PX@h; om=np.linalg.norm(v2)**2; nuW=np.linalg.norm(PW@l)**2; rec("omega=nu+kappa^2",abs(om-nu-k2)); summary.append((name,len(X),round(nu,4),round(k2,4),round(om,4)))
        rec("C8-KAPPA (general sizes): kappa^2-4nu'(1-nu-nu')/(1-nu)",k2*(1-nu)-4*nuW*(1-nu-nuW))
        phi=v2.conj()@V[:,X]; f=phi/s[X]; TT=VA.conj().T@PX@VA-(.75*np.outer(s[A],s[A])+(nu-.25)*np.outer(lam.conj(),lam)); np.fill_diagonal(TT,0); rec("(T2) entries",abs(TT).max())
        q1,s1,_=np.linalg.svd(np.column_stack([psi[:,None],U_,(PX-PW)@U_]),full_matrices=False); q1=q1[:,s1>1e-8]; rec("1+16 dims",abs(q1.shape[1]-17)); PR=np.eye(d)-q1@q1.conj().T; T=PR@V[:,X]; nt=np.linalg.norm(T,axis=0)
        # D_X edges
        for i in range(10):
            for j in range(i+1,10):
                if not (adj[A[i],X]&adj[A[j],X]).any(): rec("D_X-edge: |conj(r)r'+K|",abs(np.conj(r[i])*r[j]+3/(4*nu-1)))
        for j,x in enumerate(X):
            N=[i for i in range(10) if adj[A[i],x]]; n=len(N); Ux=uu[[A[i] for i in N]].sum()
            rec("C8-TWO (F)",abs(phi[j])**2-uu[x]); rec("C8-TWO (C1)",abs(sum(c[A[i]]*(3+r[i]*np.conj(f[j])) for i in N)-1))
            if n<=2: rec("C8-TWO n<=2",c[x]-1/12)
            if n<=1: rec("C8-TWO n=1",c[x]-1/33)
            wx=w.conj()@V[:,x]; rec("C8-BUDGET",4*c[x]*(n-3-Ux)*(1-Ux)-abs(wx)**2); rec("C8-BUDGET identity",abs(c[x]*(n-3-Ux)-np.conj(phi[j])*wx+(1-Ux)*abs(phi[j])**2))
            pm=True
            for i in N:
                rec("edge formula",abs(G[A[i],x]-3*s[A[i]]*s[x]-np.conj(lam[i])*phi[j]))
                if (3+np.conj(r[i])*f[j]).real<=0: rec("C8-NEG",(1-uu[A[i]])*(1-uu[x])-9*uu[A[i]]*uu[x]); rec("C8-NEG sum",.5-uu[A[i]]-uu[x])
                for i2 in N:
                    if i2==i: continue
                    z=np.conj(r[i])*f[j]; z2=np.conj(r[i2])*f[j]; re=(np.conj(r[i])*r[i2]).real; L=c[x]*((3+z)*(3+np.conj(z2))).real; D2=abs(r[i]-r[i2])**2
                    rec("C8-RPM form 1",L-(.75+(nu-.25)*re+(om-abs(phi[j])**2)*D2/4)); rec("C8-RPM form 2",c[x]*abs(3+np.conj(f[j])*(r[i]+r[i2])/2)**2-(.75+(nu-.25)*re+om*D2/4))
                    rec("C8-RPM slack is not vacuous: -(rhs-lhs) smallest",-( .75+(nu-.25)*re+(om-abs(phi[j])**2)*D2/4-L)); 
                    if L>.75+(nu-.25)*re+1e-9: pm=False
            if pm and nu<.25: rec("C8-PMSUM event (PM' holds at x): (12c-1)(1/4-nu)-|phi|^2",(12*c[x]-1)*(.25-nu)-abs(phi[j])**2)
            for i in range(10):
                if not adj[A[i],x] and not (adj[A[i],Wc]&adj[x,Wc]).any(): rec("C8-UNC: |3ss'+conj(lam)phi|",abs(3*s[A[i]]*s[x]+np.conj(lam[i])*phi[j])); rec("C8-UNC: smallest 3ss' (nonvacuous), negated",-3*s[A[i]]*s[x])
            for j2 in range(j+1,len(X)):
                x2=X[j2]
                if not (adj[x,A]&adj[x2,A]).any(): rec("C8-TS",3*s[x]*s[x2]/max(1,abs(4*nu-1))-nt[j]*nt[j2])
        for i in range(10):
            if uu[A[i]]<1e-10:
                NX=[x for x in X if adj[A[i],x]]; rec("C8-RIGID: |sum_N c_x-1/3| at rigid a",abs(c[NX].sum()-1/3)); rec("C8-RIGID: |sum_N u_x-(m-3)|",abs(uu[NX].sum()-(len(NX)-3)))
                rec("rigid a isolated in D_X (violations)",sum(1 for j in range(10) if j!=i and not (adj[A[i],X]&adj[A[j],X]).any()))
cnt=0
for t in range(60):
    nb=int(rng.integers(0,3)); nc=int(rng.integers(0 if nb else 1,3)); SB=list(rng.permutation(NB)[:nb]); SC=list(rng.permutation(NC)[:nc]); S=SB+SC; real=rng.random()<.4; tuned=rng.random()<.5
    comps=[component(x,S,real,tuned) for x in S]; 
    if rng.random()<.4: comps.append(component(S[0],S,real,tuned))
    ts=rng.dirichlet(np.ones(len(comps))*rng.choice([.3,1,3])); V,psi,ctx,lab=mix(comps,ts); cnt+=1
    if len(comps)==1 and rng.random()<.5: continue
    test(V,psi,ctx,"mix%d%s%s"%(t,"R" if real else "C","t" if tuned else ""))
print("realizations:",cnt); print("(name,|X|,nu,kappa^2,omega):"); 
for z in summary[:40]: print("  ",z)
inter=[z for z in summary if .001<z[2]<.999]; print("cases with 0<nu<1: %d ; with kappa^2>1e-4: %d ; with nu in (.25,.999): %d ; max kappa^2 %.4f"%(len(inter),sum(z[3]>1e-4 for z in summary),sum(.25<z[2]<.999 for z in summary),max(z[3] for z in summary)))
for k,v in W.items(): print("  %-66s max %.2e (%d)"%(k,v[0],v[1]))
