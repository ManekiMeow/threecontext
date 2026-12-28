"""Exploration, two events x,y with neighbours b,e; x sees e only.  Unknown: tx,ty,tb,te, o=[y,b], c=[Px,Pb]; [y,e]=ty-o, [x,e]=tx.
Blocks {psi,x,y,V_b}, {psi,x,y,V_e}, {psi,x,y,A_b,A_e} with V=2(P+T)f-f, A=(2P-1)f."""
import cvxpy as cp, numpy as np
np.set_printoptions(precision=4,suppress=True,linewidth=170)
def kap(m,a): return min((m-(1+a)*k)**2/(m*k) for k in range(1,m+1))
def run(ineq,blocks=(1,1,1),merge=False,dual=False):
    tx,ty,tb,te,o,c,mu=[cp.Variable() for _ in range(7)]; d=tx+ty; u=tb+te
    def M(rows): return cp.bmat([[cp.reshape(z,(1,1),order='C') if not np.isscalar(z) else np.array([[z]]) for z in r] for r in rows])
    Bb=M([[9.,tx,ty,3*tb],[tx,tx,0.,2*c],[ty,0.,ty,o],[3*tb,2*c,o,tb]]); Be=M([[9.,tx,ty,3*te],[tx,tx,0.,tx],[ty,0.,ty,ty-o],[3*te,tx,ty-o,te]])
    BA=M([[9.,tx,ty,tb,te],[tx,tx,0.,2*c,-tx],[ty,0.,ty,-o,o-ty],[tb,2*c,-o,tb,0.],[te,-tx,o-ty,0.,te]])
    if merge: BA=M([[9.,tx,ty,u],[tx,tx,0.,2*c-tx],[ty,0.,ty,-ty],[u,2*c-tx,-ty,u]])
    con=[b>>0 for b,k in zip((Bb,Be,BA),blocks) if k]+[ineq(d,u,c)>=mu,mu<=30]; p=cp.Problem(cp.Maximize(mu),con); p.solve(solver=cp.CLARABEL)
    r=round(float(p.value),4) if p.value is not None else None
    return (r,[c_.dual_value for c_ in con],[float(z.value) for z in (tx,ty,tb,te,o,c)]) if dual else r
note=lambda d,u,c:(120*d+8*u-32*c-135)/16
def K8(a): return lambda d,u,c:9*a*a+(2*a-1-kap(8,a))*(9-u)+(8-6*a)*(9-d)-4*(9-d-u+c)
if __name__=='__main__':
    print('note 33 inequality',run(note),'one square for A_b+A_e:',run(note,merge=True),'no A',run(note,(1,1,0)),'no V_b',run(note,(0,1,1)),'no V_e',run(note,(1,0,1)))
    for a in (1.2,1.4,1.5,5/3,1.75,1.8,2.,2.2): print('K8 a=%.3f'%a,run(K8(a)),run(K8(a),merge=True),run(K8(a),(1,1,0)),run(K8(a),(0,1,1)),run(K8(a),(1,0,1)))
