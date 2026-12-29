"""Random tests of the two geometric steps of the sharper C8-ROBUST.
(G) planar vectors v1 != 0, v2, v3, v4 with v2,v3,v4 pairwise obtuse; v1 in the gap (i,j), k the third; l in {i,j} with smaller norm; b_i = max(0, v1.v_i):
    v_k.v_l >= -|v_k| (b_i + b_j)/|v1|.
(T) n = 3: with c_i = (1-u_i)/9, r_i = 3 sqrt(u_i/(1-u_i)) e^{i th_i}, sum c_i (3 + r_i f) = 1 (complex), d >= 0:
    sum_{i != j} c_i c_j v_i.v_j >= -f^2/36, v_i = r_i + d; U <= 3 f^2."""
import numpy as np
from scipy.optimize import fsolve
rng=np.random.default_rng(2); worst=9; cnt=0
for _ in range(400000):
    th=np.sort(rng.uniform(0,2*np.pi,3)); g=np.array([th[1]-th[0],th[2]-th[1],2*np.pi-th[2]+th[0]])
    if g.min()<=np.pi/2: continue
    R=np.exp(rng.normal(0,1.5,4)); a1=rng.uniform(0,2*np.pi); v=[R[i]*np.array([np.cos(th[i]),np.sin(th[i])]) for i in range(3)]; v1=R[3]*np.array([np.cos(a1),np.sin(a1)])
    if a1>=th[2] or a1<th[0]: i,j,k=2,0,1
    elif a1<th[1]: i,j,k=0,1,2
    else: i,j,k=1,2,0
    l=i if R[i]<=R[j] else j; bi,bj=max(0,v1@v[i]),max(0,v1@v[j]); cnt+=1
    worst=min(worst,(v[k]@v[l]+R[k]*(bi+bj)/R[3])/(R[k]*R[l]))
print("(G) min normalised slack %.3e over %d configurations (must be >= -1e-12)"%(worst,cnt))
w2=9; wU=9; m=0
for _ in range(20000):
    f=rng.uniform(.02,.5); d=rng.uniform(0,.6); u3=rng.uniform(0,3*f*f)*rng.uniform(0,1); t3=rng.uniform(0,2*np.pi); u=np.array([rng.uniform(0,2*f*f),rng.uniform(0,2*f*f),u3])
    def eq(p):
        t=np.array([p[0],p[1],t3]); c=(1-u)/9; r=3*np.sqrt(u/(1-u)); return [np.sum(c*(3+r*np.cos(t)*f))-1,np.sum(c*r*np.sin(t))]
    p,info,ier,_=fsolve(eq,rng.uniform(0,2*np.pi,2),full_output=True)
    if ier!=1 or max(map(abs,eq(p)))>1e-11: continue
    t=np.array([p[0],p[1],t3]); c=(1-u)/9; r=3*np.sqrt(u/(1-u))*np.exp(1j*t); v=r+d; S=abs(np.sum(c*v))**2-np.sum(c**2*abs(v)**2); m+=1
    w2=min(w2,S+f*f/36); wU=min(wU,3*f*f-u.sum())
print("(T) min slack %.3e, min(3f^2-U) %.3e over %d solutions of C1 (both must be >= -1e-12)"%(w2,wU,m))
