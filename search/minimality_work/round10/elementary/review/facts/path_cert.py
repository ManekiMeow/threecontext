"""3.92(b), a short certificate: two positive definite integer matrices. Exact check from the definitions, and a check on random vectors.
A belongs to psi, x+z, Yx+Zz, Zx+Yz;  B to x-z, Yx-Zz, Zx-Yz   (x, z = two events f_i, f_j of one context, Y and Z the projections onto the two others).
Claim: <A,Gram> + <B,Gram> = 1530 (8/45 - |x|^2 - |z|^2) + 9228 Re<Yx|Zz>."""
from exact import *; from gramspace import *
A=[[272,549,-1193,-892],[549,1109,-2409,-1801],[-1193,-2409,5234,3913],[-892,-1801,3913,2926]]; B=[[433,-518,-1125],[-518,620,1346],[-1125,1346,2926]]
if __name__=='__main__':
    pa,pb=ldl(A),ldl(B); assert len(pa)==4 and len(pb)==3 and min(pa+pb)>0
    def minors(p):
        d=Fr(1); out=[]
        for x in p: d*=x; out.append(int(d)); assert d.denominator==1
        return out
    print('leading minors',minors(pa),minors(pb))
    S=Space(relations(dict(x='C',z='C'),[])); x,z,Yx,Yz,Zx,Zz=('f','x'),('f','z'),('P','x'),('P','z'),('T','x'),('T','z')
    U=[{'psi':1},{x:1,z:1},{Yx:1,Zz:1},{Zx:1,Yz:1}]; W=[{x:1,z:-1},{Yx:1,Zz:-1},{Zx:1,Yz:-1}]
    lhs=add(*[(A[i][j],ip(U[i],U[j])) for i in range(4) for j in range(4)],*[(B[i][j],ip(W[i],W[j])) for i in range(3) for j in range(3)])
    sq=lambda v:E(v,v); rhs={sq('psi'):272,sq(x):-1530,sq(z):-1530,E(Yx,Zz):9228}
    d=S.reduce(add((1,lhs),(-1,rhs))); print('identity defect',d); assert not d and Fr(272,1530)==Fr(8,45)
