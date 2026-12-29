"""prints the 7x7 matrix of fact 3 (first half) as integers over a common denominator and checks positivity by exact LDL^T; no input but the 18 multipliers"""
from fractions import Fraction as Q; import json
from math import lcm
lam=[Q(x) for x in json.load(open('/home/user/threecontext/search/minimality_work/round6/d19/cert_path.json'))]
E=lambda *t:{(min(i,j),max(i,j)):c for i,j,c in t}
R=[E((0,1,1),(1,1,-1)),E((0,2,1),(2,2,-1)),E((1,2,1)),E((0,3,1),(1,1,-1)),E((0,4,1),(1,1,-1)),E((0,5,1),(2,2,-1)),E((0,6,1),(2,2,-1)),E((1,3,1),(3,3,-1)),E((1,4,1),(4,4,-1)),E((2,5,1),(5,5,-1)),E((2,6,1),(6,6,-1)),E((1,5,1),(2,3,-1)),E((3,5,1),(2,3,-1)),E((1,6,1),(2,4,-1)),E((4,6,1),(2,4,-1)),E((3,4,1)),E((5,6,1)),E((3,6,1))]
M=[[Q(0)]*7 for _ in range(7)]; M[0][0]=Q(8,45); M[1][1]-=1; M[2][2]-=1
for l,r in zip(lam,R):
    for (i,j),c in r.items():
        if i==j: M[i][i]-=l*c
        else: M[i][j]-=l*c/2; M[j][i]-=l*c/2
D=lcm(*(x.denominator for r in M for x in r)); print('common denominator',D)
for r in M: print(' '.join('%8d'%int(x*D) for x in r))
A=[r[:] for r in M]; piv=[]
for k in range(7):
    p=A[k][k]; piv.append(p); assert p>0
    for i in range(k+1,7):
        f=A[i][k]/p; A[i]=[x-f*y for x,y in zip(A[i],A[k])]
print('pivots',[float(p) for p in piv])
for l,r in zip(lam,R): print(l,r)
