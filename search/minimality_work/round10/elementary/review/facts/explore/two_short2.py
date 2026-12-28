"""As two_short.py, with the averages W (8 other events of C) against psi,Y and W' (8 other events of B) against psi,X, and K8."""
from two_short import *
def run2(use,relax=(1,1,1),blocks=('b','e','A')):
    tx,ty,tb,te,o,c,mu=[cp.Variable() for _ in range(7)]; d=tx+ty; u=tb+te; Z=0.
    def M(rows): return cp.bmat([[cp.reshape(z,(1,1),order='C') if not np.isscalar(z) else np.array([[z]]) for z in r] for r in rows])
    B=dict(b=M([[9.,tx,ty,3*tb],[tx,tx,0.,2*c],[ty,0.,ty,o],[3*tb,2*c,o,tb]]),e=M([[9.,tx,ty,3*te],[tx,tx,0.,tx],[ty,0.,ty,ty-o],[3*te,tx,ty-o,te]]),A=M([[9.,tx,ty,tb,te],[tx,tx,0.,2*c,-tx],[ty,0.,ty,-o,o-ty],[tb,2*c,-o,tb,0.],[te,-tx,o-ty,0.,te]]))
    con=[B[k]>>0 for k in blocks]
    if 'W' in use: con.append(M([[9.,u,27-3*d],[u,u,3*u-d-2*c],[27-3*d,3*u-d-2*c,8*(9-d)-mu]])>>0)
    if "W'" in use: con.append(M([[9.,tx,ty,27-3*u],[tx,tx,0.,4*c*0+2*tx-2*c],[ty,0.,ty,2*ty],[27-3*u,2*tx-2*c,2*ty,8*(9-u)-mu]])>>0)
    for a in use:
        if isinstance(a,float): con.append(K8(a)(d,u,c)>=mu)
    if 'd' in use: con.append(d-1>=.2*mu)
    p=cp.Problem(cp.Maximize(mu),con+[mu<=30]); p.solve(solver=cp.CLARABEL); return None if p.value is None else (round(float(p.value),4),[round(float(z.value),4) for z in (tx,ty,tb,te,o,c)])
if __name__=='__main__':
    for use in (['W'],["W'"],['W',"W'"],['W',"W'",'d'],['W',1.8,2.,'d'],['W',"W'",1.6,1.8,2.,'d']): print(use,run2(use))
