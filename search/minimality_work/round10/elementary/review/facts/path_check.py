"""3.92(b): exact check of the authors' certificate cert_path.json, from the definitions (own relations, own elimination)."""
import json; from exact import *; from gramspace import *
L=[Fr(s) for s in json.load(open('/home/user/threecontext/search/minimality_work/round6/d19/cert_path.json'))]; assert len(L)==18
V=['psi',('f','x'),('f','z'),('P','x'),('T','x'),('P','z'),('T','z')]          # z stands for x'; P = projection onto Y, T = projection onto Z
A=[{(0,1):1,(1,1):-1},{(0,2):1,(2,2):-1},{(1,2):1},{(0,3):1,(1,1):-1},{(0,4):1,(1,1):-1},{(0,5):1,(2,2):-1},{(0,6):1,(2,2):-1},{(1,3):1,(3,3):-1},{(1,4):1,(4,4):-1},{(2,5):1,(5,5):-1},{(2,6):1,(6,6):-1},{(1,5):1,(2,3):-1},{(3,5):1,(2,3):-1},{(1,6):1,(2,4):-1},{(4,6):1,(2,4):-1},{(3,4):1},{(5,6):1},{(3,6):1}]
S=Space(relations(dict(x='C',z='C'),[]))
for k,a in enumerate(A): z=S.reduce({E(V[i],V[j]):v for (i,j),v in a.items()}); print('relation',k+1,'follows from the definitions:',not z)
Q=[[Fr(0)]*7 for _ in range(7)]; Q[0][0]+=Fr(8,45); Q[1][1]-=1; Q[2][2]-=1
for l,a in zip(L,A):
    for (i,j),v in a.items():
        if i==j: Q[i][i]-=l*v
        else: Q[i][j]-=l*v/2; Q[j][i]-=l*v/2
p=ldl(Q); print('pivots',[float(x) for x in p]); assert len(p)==7 and min(p)>0
tr=add(*[(Q[i][j],{E(V[i],V[j]):1}) for i in range(7) for j in range(7)]); sq=lambda v:E(v,v)
goal={sq('psi'):Fr(8,45),sq(V[1]):-1,sq(V[2]):-1,E(V[3],V[6]):6}; z=S.reduce(add((1,tr),(-1,goal))); print('tr(QG) = 8/45 - c - c\' + 6 [P x,T x\'] : defect',z); assert not z
