"""Strict expansion for two events (note 33): exact check of both identities and of positive definiteness, from the definitions."""
import re; from exact import *; from gramspace import *
NOTE='/tmp/claude-0/s/787916103361/scratchpad/astra2/exclusions/33-two-hall.md'
t=open(NOTE).read(); block=t[t.index('```')+3:]; block=block[:block.index('```')]
M=[[int(w) for w in l.split()] for l in block.strip().split('\n')]; assert len(M)==9 and all(len(r)==9 for r in M) and all(M[i][j]==M[j][i] for i in range(9) for j in range(9))
p=ldl(M); assert len(p)==9 and min(p)>0
minors=[]; d=Fr(1)
for x in p: d*=x; minors.append(d)
print('leading minors',[int(m) for m in minors]); assert all(m.denominator==1 for m in minors)
quoted=[int(w) for w in re.findall(r'\d+',t[t.index('principal minors are'):t.index('Using the identities')])]; print('equal to the quoted minors',quoted==[int(m) for m in minors])
ev=dict(x='C',y='C',b='B',e='B'); R=relations(ev,[('x','e'),('y','b'),('y','e')])
sq=lambda i:E(('f',i),('f',i)); R+= [ {E(('f','x'),('f','b')):1,E(('f','x'),('f','e')):1,sq('x'):-1}, {E(('f','y'),('f','b')):1,E(('f','y'),('f','e')):1,sq('y'):-1} ]     # all B-neighbours of x and y are b, e
S=Space(R)
V=['psi',('f','x'),('f','y'),('f','b'),('f','e'),('P','b'),('P','e'),('T','b'),('T','e')]
tr=add(*[(M[i][j],{E(V[i],V[j]):1}) for i in range(9) for j in range(9)])
X=comb((1,('f','x')),(1,('f','y'))); Y=comb((1,('f','b')),(1,('f','e'))); PX=comb((1,('P','x')),(1,('P','y'))); PY=comb((1,('P','b')),(1,('P','e'))); TX=comb((1,('T','x')),(1,('T','y')))
psi={'psi':1}; dd=ip(X,X); u=ip(Y,Y); c=ip(PX,PY); nine=ip(psi,psi)                       # |psi|^2 = 9
target=add((15,nine),(-120,dd),(-8,u),(32,c))
r=S.reduce(add((1,tr),(-31,target))); print('tr(MG) - 31(135-120d-8u+32c) reduces to',r); assert not r
W=comb((3,psi),(-2,PX),(-2,TX),(1,X)); H=comb((Fr(11,4),psi),(Fr(-2,4),Y))
lhs=add((8,nine),(-8,dd),(-2,ip(W,H)),(1,ip(H,H))); r=S.reduce(add((16,lhs),(1,target))); print('16*(8 sum |V_i-H/8|^2) + (135-120d-8u+32c) reduces to',r); assert not r
# statements of section 1 of the note
for name,form in dict(XY_equals_d=add((1,ip(X,Y)),(-1,dd)), WY=add((1,ip(W,Y)),(-3,u),(1,dd),(2,c)), W_psi=add((1,ip(W,psi)),(-3,nine),(3,dd)), c_is_xPb=add((1,c),(-1,ip({('f','x'):1},{('P','b'):1})))).items(): z=S.reduce(form); print(name,'holds',not z); assert not z
print('free entries of the relations', len({k for i in range(9) for j in range(9) for k in S.reduce({E(V[i],V[j]):1})}))
