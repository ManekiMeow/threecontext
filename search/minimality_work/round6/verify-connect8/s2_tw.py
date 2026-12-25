"""Referee session 2: twisted splits of H33 (see VERDICTS.md S2.3 (ii)): genuine realizations, |A|=10, eight planes, nu in (0,1), kappa != 0, D_X-edges."""
import os, sys, warnings
warnings.filterwarnings("ignore"); os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
argv=sys.argv; sys.argv=[argv[0]]
import importlib.util, io, contextlib
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"s2_mix.py")).read().split("cnt=0\nfor t in range(60)")[0]
ns={"__name__":"mixlib"}; exec(compile(src,"s2_mix_lib","exec"),ns); globals().update({k:ns[k] for k in ("V0","psi0","I0","G0","D0","s0","u","NB","NC","rec","test","W","summary")})
sys.argv=argv; rng=np.random.default_rng(int(argv[1]) if len(argv)>1 else 1); T=int(argv[2]) if len(argv)>2 else 60; ns["rng"]=np.random.default_rng(99)
adjH=abs(G0)>1e-9; np.fill_diagonal(adjH,False); ctx0={x:k for k in range(3) for x in I0[k]}
def cph(real): return rng.choice([-1.,1.]) if real else np.exp(1j*rng.uniform(0,2*np.pi))
def build(SB,SC,real,edgeX=None,full=False):
    """returns V,psi,ctx or None.  edgeX in (None,1,2): make u',u'' a D_X-edge for X=context edgeX (needs its four lines through u in S)."""
    nb,nc=len(SB),len(SC); beta=np.zeros((nb,nc),complex)
    for i,b in enumerate(SB):
        for j,c in enumerate(SC):
            if adjH[b,c]: beta[i,j]=rng.normal()*cph(real)
    if nb and nc:
        sv=np.linalg.norm(beta,2); 
        if sv>0: beta*=rng.uniform(.2,.999)/sv
    Gm=np.block([[np.eye(nb),beta],[beta.conj().T,np.eye(nc)]]) if nb+nc else np.zeros((0,0)); lab=list(SB)+list(SC)
    x=np.array([ (rng.normal()*cph(real) if adjH[u,p] else 0) for p in lab],complex)   # <m_p|m_u>
    au=np.sqrt(rng.uniform(.1,.9)); bu=np.sqrt(1-au**2)*cph(real); au=au*cph(real); ab={u:(au,bu)}
    for p in lab: a=np.sqrt(rng.uniform(.08,.92)); ab[p]=(a*cph(real),np.sqrt(1-a*a)*cph(real))
    if edgeX:
        g0=1/np.sqrt(12)
        for k,p in enumerate(lab):
            if ctx0[p]==edgeX and adjH[u,p]:
                ac=abs(bu)*cph(real); bc=abs(au)*cph(real); ab[p]=(ac,bc); x[k]=np.conj(-np.conj(au)*ac*G0[u,p]/(np.conj(bu)*bc))
            elif ctx0[p]!=edgeX: x[k]*=.3*rng.uniform()
        q=(x.conj()@np.linalg.solve(Gm,x)).real
        if q>1: return None
    else:
        q=(x.conj()@np.linalg.solve(Gm,x)).real if len(lab) else 0
        if q>0: x*=np.sqrt((1. if full else rng.uniform(.02,.99))/q)
        q=(x.conj()@np.linalg.solve(Gm,x)).real if len(lab) else 0
    GG=np.block([[Gm,x[:,None]],[x.conj()[None,:],np.ones((1,1))]]); w,U=np.linalg.eigh(GG)
    if w.min()<-1e-10: return None
    k=w>1e-11; M=(U[:,k]*np.sqrt(w[k])).conj().T; dm=M.shape[0]; D=D0+dm; mv={p:np.concatenate([np.zeros(D0,complex),M[:,i]]) for i,p in enumerate(lab+[u])}
    cols=[]; ctx=[]
    for p in range(V0.shape[1]):
        g=np.concatenate([V0[:,p],np.zeros(dm,complex)])
        if p in mv: a,b=ab[p]; new=[a*g+b*mv[p],-np.conj(b)*g+np.conj(a)*mv[p]]
        else: new=[g]
        for z in new: z=z*(z.conj()@np.concatenate([psi0,np.zeros(dm)])); cols.append(z/np.linalg.norm(z)); ctx.append(ctx0[p])
    return np.column_stack(cols),np.concatenate([psi0,np.zeros(dm,complex)]),ctx
if __name__=="__main__":
    edges=0; made=0
    for t in range(T):
        real=rng.random()<.35; mode=t%3; LB,LC=I0[1],I0[2]
        if mode==0: SB=sorted(rng.permutation(LB)[:rng.integers(1,7)]); SC=sorted(rng.permutation(LC)[:rng.integers(1,7)]); eX=None
        elif mode==1:  # force kappa: a C-line through u and B-lines parallel to it, and vice versa
            c=int(rng.choice(NC)); SC=[c]; SB=[b for b in LB if adjH[b,c]]; b=int(rng.choice(NB)); SB=sorted(set(SB+[b])); SC=sorted(set(SC+[z for z in LC if adjH[b,z]])); eX=None
        else:
            eX=int(rng.integers(1,3)); full4=NB if eX==1 else NC; other=list(rng.permutation(LC if eX==1 else LB)[:rng.integers(0,6)]); extra=list(rng.permutation(LB if eX==1 else LC)[:rng.integers(0,3)]); S1=sorted(set(full4+extra)); SB,SC=(S1,sorted(other)) if eX==1 else (sorted(other),S1)
        o=build(SB,SC,real,eX,full=rng.random()<.3)
        if o is None: continue
        made+=1; n0=W.get("D_X-edge: |conj(r)r'+K|",(0,0))[1]; test(*o,"tw%d%s"%(t,"R" if real else "C")); edges+=W.get("D_X-edge: |conj(r)r'+K|",(0,0))[1]-n0
    print("realizations:",made," D_X-edges found:",edges); 
    print("sample (name,|X|,nu,kappa^2,omega):"); [print("  ",tuple(float(q) if isinstance(q,np.floating) else q for q in z)) for z in summary[:24]]
    a=np.array([z[2:5] for z in summary],float); print("cases:",len(a)," 0<nu<1:",int(((a[:,0]>1e-3)&(a[:,0]<.999)).sum())," kappa^2>1e-3:",int((a[:,1]>1e-3).sum())," max kappa^2 %.3f"%a[:,1].max()," omega<=1/50:",int((a[:,2]<=.02).sum()))
    for k,v in W.items(): print("  %-66s max %.2e (%d)"%(k,v[0],v[1]))
