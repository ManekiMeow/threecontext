"""Rational bounds and skew identities for Theorem 3.48bp and Example 3.48bq."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

assert (71-F(2,7))/640 == F(99,896)

assert F(9,4)*F('.5027')**2/(8-F('.5027')) > F('.07583')
a,b=F('.36'),F('.14')
assert a*(F('.5027')-(a+b)/2)==F('.090972')
assert (a/b-1)/4==F(11,28)
u=F('.038')
assert (1-u)**2+u**2==F('.926888')
assert 16*min(F('.07583'),F('.090972')-F(11,28)*u)-F('.926888') > F(2,7)
assert F('.07583')+(F(1,9)+F(2,7))/8>F(1,8)
print("global star constants checked")


q=F(3,35)
d2=F(23,35)
a2=F(35**2, 96**2*3)
assert F(13,48)**3 == F(3,32)**2+a2/4
assert 1-3*F(13,48)-2*F(3,32)==0
assert -F(5,8)-4*F(3,32)==-1
assert d2+4*q==1
assert (1-q)/4==1-9*q
assert F(2,35)/4==1-9*d2/6
assert F(4,5)**2<d2
assert 3<F(7,4)**2
assert a2*F(18**2*3,35**2)==F(3,16)**2
assert (9*q-q/4)/4==F(3,16)
assert 4*a2==F(1225,6912)
print("Local matching constants checked")

def prod(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


K0=[[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]]
K1=[[0,0,0,1],[0,0,1,0],[0,-1,0,0],[-1,0,0,0]]
assert prod(K0,K0)==prod(K1,K1)==[[-int(i==j) for i in range(4)]for j in range(4)]
assert prod(K0,K1)==[[-x for x in r]for r in prod(K1,K0)]
P=[[F(1,4)]*4 for _ in range(4)]
for K,base,first in [(K0,-1,F(-1,2)),(K1,0,0)]:
    A,B=prod(P,K),prod(K,P)
    for i,j in [(0,1),(2,3)]:
        assert K[i][j]==base and A[i][j]+B[i][j]==first
        assert prod(A,P)[i][j]==0
print("Skew and event identities checked")
