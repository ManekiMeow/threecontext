"""LP relaxation over event types for the pair (A,X), X a 10-event context, A rank one (guidance first).
b-types (n,u,theta): phi = sqrt(u)cos, y = sqrt(u/(1-g^2)) sin, U from (E1) must lie in [0,1].
a-types (n,u,U): f = (n-U)/9 in [0,1], c = (1-u)/9.  Maximise sum_b C(n_b,2) (pairs of A covered by B) and report."""
import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np, sys, time
from scipy.optimize import linprog
ug = np.unique(np.concatenate([np.linspace(0,.3,16), np.linspace(.3,.95,14)]))
def types_b(g, nth=36):
    n, u, th = np.meshgrid(np.arange(1,11), ug, np.linspace(0,np.pi,nth,endpoint=False), indexing='ij')
    n, u, th = n.ravel().astype(float), u.ravel(), th.ravel()
    c = (1-u)/9; ph = np.sqrt(u)*np.cos(th); y = np.sqrt(u/(1-g*g))*np.sin(th); lam = (ph+g*y)/2
    U = (c*(n-3)+ph*lam)/(c+ph*ph); ok = (U >= -1e-9) & (U <= 1+1e-9)
    return [v[ok] for v in (n,u,c,ph,y,lam,np.clip(U,0,1))]
def types_a():
    n, u, U = np.meshgrid(np.arange(1,11), ug, np.linspace(0,1,11), indexing='ij')
    n, u, U = n.ravel().astype(float), u.ravel(), U.ravel(); f = (n-U)/9; ok = (f < .999) & (U >= u*0)
    return n[ok], u[ok], (1-u[ok])/9, U[ok], f[ok]
def solve(a, bB, need=45., full=False, extra=True):
    g = bB + .75*a/bB; nuB = bB*g; de = bB - .75*a/bB
    if g >= 1: return None
    nb,ub,cb,ph,y,lam,Ub = types_b(g); na,ua,ca,Ua,fa = types_a(); NB, NA = len(nb), len(na)
    h = (2-6*fa)/(1-fa); z = np.zeros
    E = [np.r_[np.ones(NB), z(NA)], np.r_[z(NB), np.ones(NA)], np.r_[ub, z(NA)], np.r_[z(NB), ua], np.r_[ph**2, z(NA)],
         np.r_[ph*y, z(NA)], np.r_[nb, -na], np.r_[Ub, -ua*na], np.r_[-ub*nb, Ua]]
    e = [10,10,1,1,g*g,de,0,0,0]
    A = [np.r_[z(NB), -ca*h]]; b = [-(nuB-g*g)]
    if extra: A += [np.r_[-Ub*(nb-1), z(NA)]]; b += [-9.]
    if extra: A += [np.r_[z(NB), -na*(na-1)/2]]; b += [-45.]
    r = linprog(-np.r_[nb*(nb-1)/2, z(NA)], A_ub=np.array(A), b_ub=b, A_eq=np.array(E), b_eq=e, bounds=(0,None), method='highs')
    if full: return r, (nb,ub,cb,ph,y,lam,Ub), (na,ua,ca,Ua,fa)
    return -r.fun if r.status == 0 else (0. if r.status == 2 else np.nan)
if __name__ == "__main__":
    t0 = time.time()
    for ex in (False, True):
        print("extra covering constraints:", ex)
        for a in (.02,.1,.2,.228,.3):
            row = []
            for bB in (.2,.35,.5,.65,.8,.95):
                v = solve(a, bB, extra=ex); row.append("  --  " if v is None else "%6.2f" % v)
            print("a=%.3f" % a, row)
    print("time", time.time()-t0)
