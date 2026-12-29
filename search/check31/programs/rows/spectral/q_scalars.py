"""Exact scalar comparisons of the proof that |A E B|_F^2 > 1/288 for two tens (own list, from my own derivation)."""
from fractions import Fraction as F
from math import isqrt
def up(x, n=10**12):  # rational upper bound of sqrt
    x = F(x); return F(isqrt(x.numerator*n*n//x.denominator)+1, n)
def lo(x, n=10**12):
    x = F(x); return F(isqrt(x.numerator*n*n//x.denominator), n)
t = F(1, 288); phi = lambda m: (1-3*m)**2/(4*m*(1-m)); out = []
def T(name, c): out.append(c); print("ok  " if c else "FAIL", name)
T("two columns meeting four of nine", phi((4-F(9, 20))/9)/9 > t)
K = (1+2*up(t))*up(t); T("|K| < .066", K < F(66, 1000)); T("180|K|^2 < .79", 180*K**2 < F(79, 100))
for e in (F(9, 20), F(11, 20)): T(f"four missing pairs eps={e}", (F(4, 3)-F(8, 5)*e)/up(32) > F(8, 100))
T("nine missing pairs", (3-F(11, 4)*F(9, 20))/up(72) > F(17, 100))
e = F(9, 20); T("column term", 4*t*(1+e*(5-e)/(2-e)**2) < F(4, 100) and F(17, 100)-F(4, 100) > F(66, 1000))
for l, c, lam in ((4, F(3, 4), F(16, 5)), (9, F(1), F(11, 2))):
    m = max(F(5*d, 12)+(l+min(l-d, d*(d-1)//2)+c*d)/(d+c) for d in range(1, min(l, 8)+1)); T(f"degree weights l={l} {m}", m <= lam)
T("no degree <=2 or >=5", F(9, 20) > 81*t)
a = F(9, 20); T("k<=5", all((k-4)**2 > 81*t*(k+1/a) for k in range(6, 11)))
T("three mismatched columns", 2*F(9, 20)**2 > 81*t)
T("k=5 with low x", (2-F(11, 20))**2 > 81*t*(5+1/a))
a = F(11, 20); b, c = F(9, 10), 2
for k in range(0, 5):
    V = up(81*t*(k+1/a)); T(f"k={k}", b*(15-3*k)+c*(k-3-V)-F(13, 10) > 180*K**2)
V = up(81*t*(5+1/a)); T("k=5", 3*c*(2-V)-F(26, 10) > 180*K**2)
T("vertex sum 1.30", (2*F(9, 10)-b)+2*(2*F(11, 20)-b) == F(13, 10))
T("d0=117/1000 below 1/sqrt72", F(117, 1000)**2 < F(1, 72)); T("1/75 below 2/sqrt72", F(1, 75) < 2*lo(F(1, 72)))
print("all", all(out), len(out))
