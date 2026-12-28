"""Strict expansion for three events (note 35): exact check of the two integer certificates and of every number of section 1, from the definitions."""
import json; from exact import *; from gramspace import *
D=json.load(open('/tmp/claude-0/s/787916103361/scratchpad/astra2/search/degree30/three_hall.json')); assert len(D)==2
ev={0:'C',1:'C',2:'C',6:'C',3:'B',4:'B',5:'B'}; six=[(i,j) for i in range(3) for j in range(3,6) if j!=i+3]       # rows 0,1,2,6 in C, columns 3,4,5 in B
sq=lambda i:E(('f',i),('f',i)); psi={'psi':1}
for (scale,b,low),(edges,free,name) in zip(D,(([(6,3)],[],'row 6 meets only column 3'),([(6,3),(6,4)],[(6,5)],'row 6 meets columns 3 and 4, nothing assumed about column 5'))):
    n=22; assert [len(r) for r in low]==list(range(1,23)) and all(type(x) is int for r in low for x in r) and all(type(x) is int for x in b+[scale]) and scale>0
    M=[[low[max(i,j)][min(i,j)] for j in range(n)] for i in range(n)]; p=ldl(M); assert len(p)==n and min(p)>0; det=Fr(1)
    for x in p: det*=x
    V=['psi']+[(a,i) for i in range(7) for a in 'fPT']
    S=Space(relations(ev,six+edges,free))
    tr=add(*[(M[i][j],{E(V[i],V[j]):1}) for i in range(n) for j in range(n)])
    conf=add(*[(b[i],add((1,{sq(i):1}),*[(-1,{E(('f',i),('f',j)):1}) for j in (3,4,5)])) for i in range(3)])      # zero, because all B-neighbours of rows 0,1,2 are 3,4,5
    I=(0,1,2,6); R=comb((1,psi),*[(-1,('f',i)) for i in I]); PR=comb((1,psi),*[(-1,('P',i)) for i in I]); TR=comb((1,psi),*[(-1,('T',i)) for i in I])
    goal=add((8*scale,ip(PR,TR)),(-5*scale,ip(R,R))); z=S.reduce(add((1,tr),(1,conf),(-1,goal))); print(name,': 22 positive pivots, smallest %.4f, determinant'%float(min(p)),det,'identity defect',z); assert not z
# numbers of section 1
q=Fr
kap=lambda m,a:{k:(m-(1+a)*k)**2/(m*k) for k in range(1,m+1)}
k7=kap(7,q(3,2)); print('m=7, a=3/2: kappa',min(k7.values()),'at',min(k7,key=k7.get)); assert min(k7.values())==q(1,84)
# 0 <= 9a^2+(2a-2-kappa)d'+(8-6a)u'-s'^2/9 with d'=9-v, u'=9-e, s'=18-e-v and -s'^2/9 <= (b^2-2bs')/9, b=27/2; v<=3 in the kappa term
a=q(3,2); B=q(27,2); const=9*a*a+(2*a-2)*9+(8-6*a)*9+(B*B-2*B*18)/9-q(1,84)*6; ce=-(8-6*a)+2*B/9; cv=-(2*a-2)+2*B/9; print('0 <=',const,'+',ce,'e +',cv,'v'); assert (ce,cv,const)==(4,2,-q(27,2)-q(1,14)); assert -const/2==q(95,14)
k3=kap(3,q(3,4)); print('m=3, a=3/4: charges',k3); assert k3=={1:q(25,48),2:q(1,24),3:q(9,16)}
a=q(3,4); print('coefficients of e, v:',2*a-2,4-6*a,' value at e+v=9/2:',9*a*a-q(1,2)*q(9,2)-q(9,2)**2/9); assert (2*a-2,4-6*a)==(-q(1,2),-q(1,2)) and 9*a*a-q(9,4)-q(81,4)/9==q(9,16)==q(25,48)+q(1,24)
assert q(2,3)*q(95,14)>=q(9,2)                                   # 2e+v>=95/14 and e<=v give e+v>=(2/3)(95/14)
assert 1/(q(1,2)+q(4,7))==q(14,15)
r0=q(47,8)+q(77,90)-q(95,14)+q(3,72); print('full row: 0 <=',r0); assert r0==-q(17,1260)
assert q(95,42)>q(9,4); print('all outside rows avoid V: e >=',q(95,42),'> 9/4')
print('all numbers of section 1 confirmed')
