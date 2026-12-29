"""try to violate 9 |P_T(f_i+f_j)|^2 >= 2 (Z-Y): local search over complex x_y=<g_y|g_i>, s_y=<g_y|g_j>, y in T, with |x|,|s|<=1, the compression of P_T to span(g_i,g_j) a contraction, and p_i,p_j >= 0, p_i+p_j >= 1/9 (from sum of the other eight <= 8/9)"""
import numpy as np
rng=np.random.default_rng(1); best=9
def val(x,s,pi,pj):
    G=np.array([[np.vdot(x,x),np.vdot(x,s)],[np.vdot(s,x),np.vdot(s,s)]]); l=np.linalg.eigvalsh(G)[-1]
    if l>1: x,s=x/np.sqrt(l),s/np.sqrt(l)
    Z=sum(abs(x*s)**2); Y=abs(np.vdot(x,s))**2; W=sum(abs(x*np.sqrt(pi)+s*np.sqrt(pj))**2); return 9*W-2*(Z-Y)
for n in (2,3,4,6):
    b=9
    for start in range(60):
        v=rng.normal(size=4*n); t=rng.random(); step=.5; f=lambda v,t:val(v[:n]+1j*v[n:2*n],v[2*n:3*n]+1j*v[3*n:],t/9,(1-t)/9); c=f(v,t)
        for _ in range(1500):
            w=v+step*rng.normal(size=4*n)*(rng.random(4*n)<.4); u=min(1,max(0,t+step*rng.normal()*.3)); d=f(w,u)
            if d<c: v,t,c=w,u,d
            else: step=max(step*.995,1e-4)
        b=min(b,c)
    print('|T| =',n,'smallest value found %.2e'%b)
