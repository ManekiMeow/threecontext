"""LP relaxation over event types for (A,B), both 10-event contexts, A rank one, with the per-event reach inequality (R)
 (uncovered pairs ignored: unc = 0) -- guidance.  Returns feasibility for each shape (a, beta_B)."""
import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np, sys, time
from scipy.optimize import linprog
from lp_ab import types_b, types_a
def solve2(a, bB, BA=True, uncA=0., uncB=0., umax=.96):
    """phase-1: minimise the violation t >= 0 of the reach constraints; t* > 0 means contradiction"""
    g = bB + .75*a/bB; nuB = bB*g; de = bB - .75*a/bB
    if g >= 1: return None
    nb,ub,cb,ph,y,lam,Ub = types_b(g); na,ua,ca,Ua,fa = types_a()
    k = (nb <= 8) & (ub <= umax); nb,ub,cb,ph,y,lam,Ub = [v[k] for v in (nb,ub,cb,ph,y,lam,Ub)]
    k = (na <= 8) & (ua <= umax); na,ua,ca,Ua,fa = [v[k] for v in (na,ua,ca,Ua,fa)]
    NB, NA = len(nb), len(na); z = np.zeros
    h = (2-6*fa)/(1-fa); eb = nb-Ub-3; ea = na-Ua-3; cap = lambda e: np.clip(e, 0, 2)
    ra = np.where(na <= 3, np.minimum(3*(3-na)+(na-1)*(1-ua), 2), 0); rb = np.where(nb <= 3, np.minimum(3*(3-nb)+(nb-1)*(1-ub), 2), 0)
    E = [np.r_[np.ones(NB), z(NA)], np.r_[z(NB), np.ones(NA)], np.r_[ub, z(NA)], np.r_[z(NB), ua], np.r_[ph**2, z(NA)],
         np.r_[ph*y, z(NA)], np.r_[nb, -na], np.r_[Ub, -ua*na], np.r_[-ub*nb, Ua]]
    e = [10,10,1,1,g*g,de,0,0,0]
    A = [np.r_[z(NB), -ca*h]]; b = [-(nuB-g*g)]; S = [0.]
    for wb, wa in ((( nb-Ub)/9, ca), (nb, np.ones(NA)), (Ub, ua)):
        A.append(np.r_[-cap(eb)*wb, wa*ra]); b.append(uncA); S.append(1.)
    if BA:
        for wb, wa in ((cb, (na-Ua)/9), (np.ones(NB), na), (ub, Ua)):
            A.append(np.r_[wb*rb, -cap(ea)*wa]); b.append(uncB); S.append(1.)
    A = np.c_[np.array(A), -np.array(S)]; E = np.c_[np.array(E), np.zeros(len(E))]
    r = linprog(np.r_[np.zeros(NB+NA), 1.], A_ub=A, b_ub=b, A_eq=E, b_eq=e, bounds=(0,None), method='highs')
    return r.fun if r.status == 0 else (9.99 if r.status == 2 else np.nan)
if __name__ == "__main__":
    t0 = time.time()
    for BA in (False, True):
        print("with (B;A):", BA, "  entries: minimal violation (0 = LP feasible, no contradiction)")
        for a in (.005,.02,.05,.1,.2,.228):
            row = []
            for bB in (.05,.1,.2,.35,.5,.65,.8,.95):
                v = solve2(a, bB, BA); row.append("  -- " if v is None else "%5.2f" % v)
            print("a=%.3f" % a, row)
    print("time", time.time()-t0)
