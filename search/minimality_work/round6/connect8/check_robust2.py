"""Interval check of the constants of the sharper C8-ROBUST (NOTES entry 11): for omega0 = 1/q and every omega <= omega0.
Quantities: A in [1/4-w/2, 1/4+w], m0 = (9/11)(1-w/Amin)-3/4, d = sqrt(w)/Amin, D <= w/4."""
from mpmath import iv
import numpy as np
iv.dps=25
def I(a,b=None): return iv.mpf([a,a if b is None else b])
def check(q):
    w=iv.mpf(1)/q; Amin=iv.mpf(1)/4-w/2; Amax=iv.mpf(1)/4+w; m0=iv.mpf(9)/11*(1-w/Amin)-iv.mpf(3)/4; d=iv.sqrt(w)/Amin; D=w/4
    ok=[]
    ok.append(('n>=5: 9D < m0',(9*D).b<m0.a))
    Lam=m0/D                                   # R1 + R_j >= m/D
    disc=Lam**2-324; Rlo=((Lam+iv.sqrt(disc))/2).a   # root of R+81/R = Lam, R > 9
    Rlo=float(Rlo)*(1-1e-9); ok.append(('Rlo+81/Rlo < Lambda and Rlo > 9',(I(Rlo)+81/I(Rlo)).b<Lam.a and Rlo>9))
    # small-t bound: smallest Rmid where it works
    def small(R): t=9/(9+I(R)); return ((Amax/2)*(3*iv.sqrt(t/(2-t))+d)**2+D*81/I(R)).b<m0.a
    Rmid=next((R for R in range(20,5000) if small(R)),None); ok.append(('small-t bound at Rmid=%s'%Rmid,Rmid is not None))
    worst=0; good=True; grid=np.linspace(Rlo,Rmid,20001)
    for a,b in zip(grid[:-1],grid[1:]):
        R=I(float(a),float(b)); s=iv.sqrt(R); F=D*(81/R+(9/s+d)*(2*R+81/R)/(s-d)); good&=F.b<m0.a; worst=max(worst,float(F.b))
    ok.append(('gap bound on [%.2f,%d]: max F %.5f < m0 %.5f'%(Rlo,Rmid,worst,float(m0.a)),bool(good)))
    f2=11*w; U=33*w; Rst=9*U/(1-U); ok.append(('n=3: (2-U)/f >= sqrt(U)',((2-U)/iv.sqrt(f2)).a>=iv.sqrt(U).b))
    ok.append(('n=3: A f^2/36 < (m0-D R*)(3-U)(2-U)/81',(Amax*f2/36).b<((m0-D*Rst)*(3-U)*(2-U)/81).a))
    return ok
for q in (180,170,165,160,155,150):
    r=check(q); print("omega0 = 1/%d :"%q,"ALL OK" if all(x[1] for x in r) else "FAIL"); 
    for x in r: print("     ",x[0],x[1])
