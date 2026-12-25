"""Check of R56-DUAL on synthetic models (same builder as check_str.py): with the true sign operators W = sign(Y_C^A) on U_1 + L,
W_B = sign(P_B1 P_C1 P_B1 - 1/4) on B1, the bound
  D_AC + D_BC <= tr(J W_LL J^* + W_B - mu Lam_1)_+ - mu(1/4 + 3eps/4) + tr(W_LL(4X^*X - 1/4)) + 2||X(1-W_LL^2)^{1/2}||_1 - tr(W_B)/4
for mu in a grid; also the coupling inequality |tr(W_ML X^*)| <= ||X(1-W_LL^2)^{1/2}||_1."""
import numpy as np, importlib.util, sys, io, contextlib
src=open('/home/user/threecontext/search/minimality_work/round7/rank56/check_str.py').read().split("err={}")[0]
ns={}; exec(src,ns); model=ns['model']; P=ns['P']; tn=ns['tn']; r3=ns['r3']
def sgn(M):
    w,V=np.linalg.eigh((M+M.conj().T)/2); return (V*np.sign(w))@V.conj().T
def psd_sqrt(M):
    w,V=np.linalg.eigh((M+M.conj().T)/2); return (V*np.sqrt(np.clip(w,0,None)))@V.conj().T
worst=9; worstc=9
for t in range(18):
    e,n1,k=[(1,6,2),(1,7,3),(2,6,2),(2,7,3),(1,8,4),(2,8,4)][t%6]
    n,(m,L,B1,C1,bN,cN,ph,R1)=model(e,n1,k)
    PR1=R1@R1.conj().T; J=PR1@L                  # n x 2 : J l (in R coordinates)
    Gam=ph.conj().T@L; X=r3/2*Gam; eps=np.trace(Gam.conj().T@Gam).real
    AR=np.hstack([m,L]); PC=P(np.hstack([cN,C1])); YC=AR.conj().T@PC@AR-np.eye(e+2)/4; W=sgn(YC); WLL=W[e:,e:]; WML=W[:e,e:]
    YBC=B1.conj().T@P(C1)@B1-np.eye(2)/4; WBs=sgn(YBC); WB=B1@WBs@B1.conj().T
    DAC=tn(YC); DBC=tn(YBC)
    cpl=np.linalg.svd(X@psd_sqrt(np.eye(2)-WLL@WLL),compute_uv=False).sum()
    worstc=min(worstc,cpl-abs(np.trace(WML@X.conj().T)))
    Lam1=J@J.conj().T@P(B1)+P(B1)@J@J.conj().T
    for mu in [0,.1,.3,1,3,10,30]:
        M=J@WLL@J.conj().T+WB-mu*Lam1; tp=np.clip(np.linalg.eigvalsh((M+M.conj().T)/2),0,None).sum()
        bound=tp-mu*(.25+.75*eps)+np.trace(WLL@(4*X.conj().T@X-np.eye(2)/4)).real+2*cpl-np.trace(WBs).real/4
        worst=min(worst,bound-(DAC+DBC))
print("R56-DUAL on 18 synthetic models x 7 multipliers: min(bound - (D_AC + D_BC)) = %.3e (must be >= 0)"%worst)
print("coupling inequality: min(rhs - lhs) = %.3e (must be >= 0)"%worstc)
