# General (structure-free) frame for a 10-event context A: y_a = (3 s_a, 2 E g_a) in C + C^d, unit vectors,
# sum y y^* = 9 (+) 4 E Pi_A E (trace 1).  Check on all examples: unit norms, frame, the general neighbourhood equation
# Lambda_{N(w)} (s_w, g_w) = (3 s_w, 2 E Pi_A g_w), and sum_{pairs} Dl = tr(Omega^2) - 1 with Dl = 2(|y_a^* y_b|^2-9c_a-9c_b+1).
from lib import *
import numpy as np, itertools
def run(R,name):
    n=R.n; ctx=R.ctx; psi=R.psi; E=R.E
    G={}
    for i in range(n):
        v=R.V[:,i]; ph=np.vdot(v,psi); G[i]=v*(np.conj(ph)/abs(ph)) if abs(ph)>1e-12 else v
    s={i:np.real(np.vdot(G[i],psi)) for i in G}
    for a in sorted(set(ctx)):
        A=[i for i in range(n) if ctx[i]==a]
        if len(A)!=10: continue
        PiA=sum(np.outer(G[i],G[i].conj()) for i in A)
        y={i:np.concatenate([[3*s[i]],2*E@G[i]]) for i in A}
        e1=max(abs(np.linalg.norm(y[i])-1) for i in A)
        Lam=sum(np.outer(y[i],y[i].conj()) for i in A)
        Om=4*E@PiA@E
        tgt=np.zeros_like(Lam); tgt[0,0]=9; tgt[1:,1:]=Om
        e2=np.linalg.norm(Lam-tgt)
        e3=0
        for w in range(n):
            if ctx[w]==a: continue
            N=[i for i in A if abs(np.vdot(G[i],G[w]))>1e-9]
            if not N: continue
            L=sum(np.outer(y[i],y[i].conj()) for i in N)
            x=np.concatenate([[s[w]],G[w]]); rhs=np.concatenate([[3*s[w]],2*E@PiA@G[w]])
            e3=max(e3,np.linalg.norm(L@x-rhs))
        c={i:s[i]**2 for i in A}
        Dl=sum(2*(abs(np.vdot(y[i],y[j]))**2-9*c[i]-9*c[j]+1) for i,j in itertools.combinations(A,2))
        trO2=np.real(np.trace(Om@Om))
        print(f"{name} A={a}: |y|-1 {e1:.1e}, frame {e2:.1e}, nbhd eq {e3:.1e}; sum_pairs Dl = {Dl:.6f}, tr(Om^2)-1 = {trO2-1:.6f}, tr Om = {np.real(np.trace(Om)):.6f}")
names=["H33","point-C","point-B","B-C","10_11_29","11_11_16","11_11_14"]
for nm,R in zip(names,all_examples()):
    run(R,nm)
