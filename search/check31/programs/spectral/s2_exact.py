"""S2. Exact scalar comparisons in the proof |A E B|_F^2 > 1/288 for two tens and any third context, and the rows built on it.
Written from my own derivation (report.md, S2); every line is one displayed inequality there."""
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
S = 10**15
def up(x): x = F(x); return F(isqrt(x.numerator*S*S//x.denominator)+1, S)
def lo(x): x = F(x); return F(isqrt(x.numerator*S*S//x.denominator), S)
OK = []
def T(n, c, *note): OK.append(bool(c)); print("ok  " if c else "FAIL", n, *[f"{float(z):.6g}" for z in note])
t = F(1, 288); W = 81*t
phi = lambda m: (1-3*m)**2/(4*m*(1-m))
e1, e2 = F(9, 20), F(11, 20)
K = (1+2*up(t))*up(t)
T("(a) |K|_F <= (1+2 sqrt t) sqrt t < .066", K < F(66, 1000), K)
T("(b) two columns with >=4 of the nine: phi((4-eps)/9)/9 > t", phi((4-e1)/9)/9 > t and (4-e1)/9 > F(1, 3), phi((4-e1)/9)/9, t)
# lambda bounds: row ratio of H+(5/12)D on the vector d_i+c. Exhaustive for l=4, and by the edge count bound for l=9
def ratio(l, c): return max(F(5*d, 12)+(l+min(l-d, d*(d-1)//2)+c*d)/(d+c) for d in range(1, min(l, 8)+1))
T("(c) lambda(4) <= 16/5, lambda(9) <= 11/2", ratio(4, F(3, 4)) <= F(16, 5) and ratio(9, F(1)) <= F(11, 2), ratio(4, F(3, 4)), ratio(9, F(1)))
T("(d) sqrt(1-s) >= 1-5s/8 up to s=16/25 >= 11/20", F(25, 64)*F(16, 25) == F(1, 4) and e2 <= F(16, 25))
for e in (e1, e2): T(f"(e) four missing pairs, eps={e}: (4/3-8eps/5)/sqrt32 > |K|", (F(4, 3)-F(8, 5)*e)/up(32) > K, (F(4, 3)-F(8, 5)*e)/up(32))
q = 4*t*(1+e1*(5-e1)/(2-e1)**2)
T("(f) one column with >=5: (3-11eps/4)/sqrt72 > |K|+q_b", (3-F(11, 4)*e1)/up(72) > K+q, (3-F(11, 4)*e1)/up(72), K+q)
T("(g) degree <=2 or >=5 impossible: 9/20 > 81t", e1 > W)
T("(h) k<=5: (k-4)^2 > 81t(k+20/9) for k=6..10", all((k-4)**2 > W*(k+1/e1) for k in range(6, 11)))
T("(i) at most two mismatched columns: 2(9/20)^2 > 81t", 2*e1**2 > W)
T("(j) k=5, S<=11/20: (2-11/20)^2 > 81t(5+20/9)", (2-e2)**2 > W*(5+1/e1))
b, c = F(9, 10), 2
T("(k) vertex value 1.30", (c*F(9, 10)-b)+2*(c*e2-b) == F(13, 10) and c*F(9, 20)-b == 0)
top = 180*K**2
for k in range(5):
    V = up(W*(k+1/e2)); L = b*(15-3*k)+c*(k-3-V)-F(13, 10); T(f"(l) k={k}: lower bound of L > 180|K|^2", L > top, L, top)
V = up(W*(5+1/e2)); L = c*(2-V+2*(2-V))-F(26, 10); T("(m) k=5", L > top and V < 2, L, top)
print("-- rows")
d0 = F(117, 1000)
T("d0 = .117 < 1/sqrt72", d0**2 < F(1, 72), up(F(1, 72)))
T("joint_strength 36Q-649>=0 is Q>=18+2/72", F(649, 36) == 18+F(2, 72))
T("joint_angles 1649-75Q>=0 from Q<=22-2d", F(1649, 75) == 22-F(1, 75) and 22-2*lo(F(1, 72)) < F(1649, 75))
# (1+d0)(11-Q/2) - d^2 - d0 with 11-Q/2 >= d equals (1-d)(d-d0) + (1+d0)(slack): coefficient check in d
for d in (F(1, 8), F(1, 2), F(1), F(3, 7)): assert (1+d0)*d-d*d-d0 == (1-d)*(d-d0)
T("row 1117(22-Q)-2000d^2-234 = 2000[(1+d0)(11-Q/2)-d^2-d0]", (1000+117) == 1000*(1+d0) and 2*117 == 2000*d0)
T("row 500(22-Q)-117 = 500[(22-Q)-2 d0]", 500*2*d0 == 117)
T("row 29(22-Q)-24d^2 follows: 58d >= 24d^2 for 0<=d<=1", 58 >= 24)
print("ALL", all(OK), len(OK))
