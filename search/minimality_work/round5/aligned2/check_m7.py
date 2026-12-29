"""Certificate for entry 14: (10,12) mixed with m = 7.  ker P1 = span(1, 1_N1, 1_N2) for two 4-sets with
|N1 cap N2| = k; list the off-diagonal values of P1 = I - P_V (exact, sympy rationals) and test for -1/2."""
import sympy as sp
for k in range(3):
    N1 = list(range(4)); N2 = list(range(4 - k, 8 - k))
    one = sp.Matrix([1] * 10); v1 = sp.Matrix([1 if i in N1 else 0 for i in range(10)]); v2 = sp.Matrix([1 if i in N2 else 0 for i in range(10)])
    B = sp.Matrix.hstack(one, v1, v2); PV = B * (B.T * B).inv() * B.T; P1 = sp.eye(10) - PV
    vals = sorted({P1[a, b] for a in range(10) for b in range(10) if a != b})
    half = [(a, b) for a in range(10) for b in range(a + 1, 10) if P1[a, b] == sp.Rational(-1, 2)]
    print("k=%d: rank P1 = %d, off-diagonal values of P1: %s; pairs with (P1)_ab = -1/2: %s" % (k, P1.rank(), vals, half))
