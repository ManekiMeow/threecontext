"""The caps t_i <= a/b used in the rows, and the slopes of d19.py:48, proved with rational arithmetic from
      1/p_i >= 1/x + 1/y + 1/(1-x-y),   (a-1)/9 <= x <= a/9, (b-1)/9 <= y <= b/9     (x, y total probabilities of the neighbours in the two other contexts).
phi(x,y) = 1/(1/x+1/y+1/z), z=1-x-y, is concave (harmonic mean of positive linear forms), grad phi = phi^2 (1/x^2-1/z^2, 1/y^2-1/z^2). At the point (x0,y0) of the table the gradient
points out of the rectangle or vanishes in each coordinate, so phi <= phi(x0,y0) there, and phi <= phi0 + phi_x (x-x0) if the y-part of the tangent plane is <= 0."""
from fractions import Fraction as F
P={(2,2):(2,2),(2,3):(2,3),(2,4):(2,F(7,2)),(2,5):(2,4),(3,5):(F(5,2),4),(4,5):(3,4),(2,6):(2,5),(3,6):(2,5),(2,7):(F(3,2),6),(3,7):(2,6),(2,8):(1,7),(4,6):(3,5),(5,5):(4,4),(3,3):(3,3),(3,4):(3,3),(4,4):(3,3)}
CAP={(2,2):(25,27),(2,3):(40,39),(2,4):(28,27),(2,5):(40,39),(3,5):(200,189),(4,5):(40,39),(2,6):(25,27),(3,6):(25,27),(2,7):(20,27),(3,7):(2,3),(2,8):(14,27),(4,6):(50,69),(5,5):(20,27),(3,3):(10,9),(3,4):(10,9),(4,4):(10,9)}
K={(2,2):F(7,48),(2,3):F(27,169),(2,4):F(11,75),(2,5):F(20,169)}
ok=True
for (a,b),(x0,y0) in P.items():
    x,y=F(x0)/9,F(y0)/9; z=1-x-y; phi=1/(1/x+1/y+1/z); gx,gy=phi**2*(1/x**2-1/z**2),phi**2*(1/y**2-1/z**2); lo=lambda n:F(n-1,9); hi=lambda n:F(n,9)
    good=all(lo(n)<=v<=hi(n) and (g==0 or g>0 and v==hi(n) or g<0 and v==lo(n)) for n,v,g in ((a,x,gx),(b,y,gy)))
    s='' if (a,b) not in K else ' slope %s %s'%(gx,gx==K[a,b]); ok&=good and 10*phi==F(*CAP[a,b]) and ((a,b) not in K or gx==K[a,b] and gx>=0 and x==hi(2))
    print((a,b),'10 phi =',10*phi,'optimal' if good else 'NOT OPTIMAL','cap',F(*CAP[a,b]),s)
# leaves: x single neighbour with p_x <= p_y(1-9p_y)/(1-5p_y) <= 1/25; (1,9): y>=8/9, x<=1/9, and 1/x+1/z >= 4/(x+z)=4/(1-y) >= 36, 1/y>=1 -> refine: 1/y + 4/(1-y) is increasing for y >= 1/3
y=F(8,9); print('(1,9): 10 phi <=',10/(1/y+4/(1-y)),F(80,297)); ok&=10/(1/y+4/(1-y))==F(80,297)
# all classes a+b<=10 are in the table or have the cap 10/9, 2/5, 80/297
print('classes without entry:',[(a,b) for a in range(2,10) for b in range(a,11-a) if (a,b) not in P]); print('ALL CONFIRMED' if ok else 'PROBLEM')
