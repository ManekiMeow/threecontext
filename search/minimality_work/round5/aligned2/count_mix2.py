"""Exact evaluation of the (11,11) mixed-family criteria of entry 12 over the integer parameters (m, n+, n-).
Criteria (all proved in NOTES entries 8, 9, 12):
  (C1) coverage: (3-n+)(3-n-) <= U(m) - 3;
  (C2) n+, n- <= 5, and n+ = 5 forces n- = 0 (five-packing lemma), likewise n- = 5 forces n+ = 0;
  (C3) mass: 10 * sum_{F4} c_z = S <= (1/(n4-1)) * [ (C(n+,2)+C(n-,2)) * 16/9 + n+ n- * 16/10 ]  (n4 >= 2),
       and sum_{F4} c_z >= 1 - m/5, i.e. S >= 10 - 2m;  also n4 >= max(3, 10 - 2m)."""
from fractions import Fraction as F
from math import floor, comb
def U(m):
    a = F(2 * m) - F(m * m, 5); b = F(25, 8) * ((9 - m) - F((9 - m) ** 2, 10))
    return min(floor(a), floor(b))
for m in range(1, 9):
    surv = []
    for a in range(6):
        for b in range(a + 1):
            n4 = a + b
            if n4 < max(3, 10 - 2 * m) or n4 > 11: continue
            if (3 - a) * (3 - b) > U(m) - 3: continue
            if (a == 5 and b > 0): continue
            Sb = (F(comb(a, 2) + comb(b, 2)) * F(16, 9) + F(a * b) * F(16, 10)) / (n4 - 1)
            if Sb < 10 - 2 * m: continue
            surv.append((a, b, float(Sb)))
    print("(11,11) m=%d:" % m, "EXCLUDED" if not surv else "survivors (n+,n-,Sbound): %s" % [(x, y, round(s, 3)) for x, y, s in surv])
# (10,12) and any |Z|: mass bound alone, n4 >= (45/4)(1 - m/5)
for m in range(1, 8):
    print("(10,12) m=%d: n4 >= %d (mass), >= %d (count), <= 12" % (m, -(-F(45, 4) * (1 - F(m, 5)) // 1), max(2, 10 - 2 * m)))
