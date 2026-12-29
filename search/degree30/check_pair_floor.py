"""Small rational checks for note 138."""
from fractions import Fraction as F

eps = F('.0018')
K = F('4.31')
assert (K**2 - 18)**2 > (3*K)**2 * eps
assert K**2 * eps < F('.19')**2
assert 2*eps == F('.06')**2
assert F('.06')*K < F('.26')
assert 1-eps > F('.998')
w = F('1.74')
assert F('.998')*(w - F(3, 2)) > F('.239')
assert eps*w < F('.056')**2
assert ((F('.231')/9-F('.0009'))/F('.06'))**2 > F(1, 16)+w/18+F('.056')/6
assert 9*F('.0072')**2/64 == F('.00000729')
print("Pair deficit and skew estimates verified")
