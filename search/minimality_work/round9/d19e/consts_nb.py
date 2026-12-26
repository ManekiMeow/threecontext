# Closed-form thresholds for entry 2 (refined DEG1-NB), exact algebra + mpmath evaluation.
import mpmath as mp
mp.mp.dps = 40
# n=5: 7s^2+10s-3 >= 0 ; n=6: 3s^2+4s-3 >= 0 ; n=7 (c_b->0 version): 5s^2+6s-9>=0
s5 = (-5+mp.sqrt(46))/7; s6 = (mp.sqrt(13)-2)/3; s7=(-3+mp.sqrt(54))/5
print("n=5: s >= %s, q >= %s" % (mp.nstr(s5,12), mp.nstr(s5**2,12)))
print("n=6: s >= %s, q >= %s" % (mp.nstr(s6,12), mp.nstr(s6**2,12)))
print("n=7 (crude): q >= %s" % mp.nstr(s7**2,12))
# n=2: s >= 1 - sqrt(2/(8-s^2)); n=3: s >= 1 - 2/sqrt(7-s^2)  (worst case c_b -> 0, c_a <= q/9)
f2 = lambda s: s - (1 - mp.sqrt(2/(8-s**2))); f3 = lambda s: s - (1 - 2/mp.sqrt(7-s**2))
r2 = mp.findroot(f2, 0.49); r3 = mp.findroot(f3, 0.24)
print("n=2: q >= %s ; n=3: q >= %s" % (mp.nstr(r2**2,12), mp.nstr(r3**2,12)))
# n=7 exact step: g(c) = sqrt((1-c)(4-6c)) - sqrt(1-4c+6c^2) - (1-1.5c) > 0 on (0,1/9]
mn = min(mp.sqrt((1-c)*(4-6*c)) - mp.sqrt(1-4*c+6*c**2) - (1-mp.mpf(3)/2*c) - c*0.5 for c in [mp.mpf(i)/9000 for i in range(1,1001)])
print("n=7: min over grid of g(c) - c/2 =", mp.nstr(mn,6))
# n>=8: L >= sqrt(6.64*8/9) - 1
print("n>=8: sqrt(6.64*8/9)-1 =", mp.nstr(mp.sqrt(mp.mpf('6.64')*8/9)-1, 8))
