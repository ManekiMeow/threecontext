"""F <= 21/10 off psi (the only spectral fact in coupled.py:145) has an elementary proof: for thirty events without triangle
tr F = 30, tr F^2 = 30+Q, tr F^3 = 30+3Q, so the sum of 2x(2x-3)^2 over the eigenvalues x of F on the complement of psi is 6; every term is >= 0, and 2x(2x-3)^2 = 6.048 > 6 at x = 21/10, increasing.
Check of the trace identities on formal configurations (they are algebraic) and of the last step in fractions."""
import sys; sys.path.insert(0,'/tmp/claude-0/s/787916103361/scratchpad/review')
from bench import *; from fractions import Fraction as Fr
for k in range(0,20):
    c=config(k,file='graphs2.txt'); S=sum(c.P); S2=S@S; Q=sum(abs(c.F[i,j])**2/(c.p[i]*c.p[j]) for i in range(30) for j in range(30) if i//10!=j//10)
    t=[np.trace(S).real,np.trace(S2).real,np.trace(S2@S).real]; dev=max(abs(t[0]-30),abs(t[1]-30-Q),abs(t[2]-30-3*Q)); six=8*(t[2]-27)-24*(t[1]-9)+18*(t[0]-3); assert dev<1e-8 and abs(six-6)<1e-7,(k,t,Q)
    if k<3: print(k,'Q %.4f'%Q,'traces',np.round(t,6),'sum over the complement of psi %.9f'%six)
x=Fr(21,10); print('2x(2x-3)^2 at 21/10 =',2*x*(2*x-3)**2,'> 6:',2*x*(2*x-3)**2>6)
