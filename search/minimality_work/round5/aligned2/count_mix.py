"""Exact-fraction evaluation of the small integer criteria of entries 8-10 (mixed family kappa in {1/3,2/3}).
Not an enumeration of graphs: only the integer parameters m (number of kappa = 1/3), class sizes n+, n- and
size counts enter."""
from fractions import Fraction as F
from math import floor
def U(m):
    a = F(2 * m) - F(m * m, 5); b = F(25, 8) * ((9 - m) - F((9 - m) ** 2, 10))
    return min(floor(a), floor(b))
print("U(m) for m=1..8:", [U(m) for m in range(1, 9)])
# (11,11): need (3-n+)(3-n-) <= U(m)-3, n+ + n- >= max(3, 10-2m), 0 <= n+- <= 5, n+ + n- <= 11
for m in range(1, 9):
    ok = [(a, b) for a in range(6) for b in range(6) if a + b >= max(3, 10 - 2 * m) and a + b <= 11
          and (3 - a) * (3 - b) <= U(m) - 3 and a >= b]
    print("(11,11) m=%d: surviving (n+,n-) with n+>=n-:" % m, ok if ok else "NONE -> excluded")
# (10,12): Y-side m <= n3/2 + 3 n4/4 + 9 n5/10 with n2+n3+n4+n5 = 10, n2+n5 <= 1
best = max(F(n3, 2) + F(3 * n4, 4) + F(9 * n5, 10) for n2 in range(2) for n5 in range(2 - n2) for n4 in range(11)
           for n3 in range(11) if n2 + n3 + n4 + n5 == 10)
print("(10,12): max of n3/2 + 3n4/4 + 9n5/10 =", best, "-> m <=", floor(best))
# (12,10) MIX-Z10: Z covers <= 6 + 27 = 33 pairs, needs >= 45 - U(m)
print("(12,10): 45 - max U =", 45 - max(U(m) for m in range(1, 9)), "> 33 -> excluded")
