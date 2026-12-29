"""d19c UNC-COUNT: A a 10-event context, a in A, U = 9 c_a = sum_{A-a} u, Y another context, e = number of pairs of
A - a without common Y-neighbour.  Claim: e >= 1 implies U >= (e/(e+1)) (1 - U)/(9 A(U)^2) =: R_e(U).
R_e is decreasing in U (A increasing), so e >= 1 is impossible for U <= U0 as soon as U0 < R_e(U0).
Computes the thresholds U*_e (bisection) and certifies with interval arithmetic: U0 = 47/1000 for e = 1
and U0 = 7/100 for e >= 6 (R_e increases with e)."""
from mpmath import mp, mpf, iv
mp.dps = 30
def A(u, ctx=mp):
    om = ctx.sqrt((8 + u)/9); eta = ctx.sqrt(u)/2
    return ctx.sqrt(om**2 + om*eta - eta**2 + 2*eta*ctx.sqrt(ctx.mpf(3)/4*om**2 + om*eta - eta**2))
def R(e, U, ctx=mp):
    return ctx.mpf(e)/(e + 1)*(1 - U)/(9*A(U, ctx)**2)
def thr(e):
    lo, hi = mpf(0), mpf('0.5')
    for _ in range(100):
        mid = (lo + hi)/2
        if mid >= R(e, mid): hi = mid
        else: lo = mid
    return hi
for e in (1, 2, 3, 4, 5, 6, 10, 20, 36):
    print("e = %2d: U*_e = %s  (c_a >= %s = 1/%s)" % (e, mp.nstr(thr(e), 6), mp.nstr(thr(e)/9, 5), mp.nstr(9/thr(e), 5)))
lo, hi = mpf(0), mpf('0.5')
for _ in range(100):
    mid = (lo + hi)/2
    if mid >= (1 - mid)/(9*A(mid)**2): hi = mid
    else: lo = mid
print("e -> infinity: U* = %s" % mp.nstr(hi, 6))
iv.dps = 30
for e, U0 in ((1, iv.mpf(47)/1000), (6, iv.mpf(7)/100)):
    r = R(e, U0, iv)
    print("interval check e = %d, U0 = %s: R_e(U0) in [%s, %s] > U0: %s" % (e, mp.nstr(U0.a, 6), mp.nstr(r.a, 8), mp.nstr(r.b, 8), r.a > U0.b))
print("certified table (U0 < R_e(U0) => at most e-1 Y-uncovered pairs in A - a whenever 9 c_a <= U0):")
for e, num in ((1, 45), (2, 57), (3, 63), (4, 67), (5, 69), (6, 70)):
    U0 = iv.mpf(num)/1000; r = R(e, U0, iv)
    print("  e >= %d impossible for 9c_a <= %s (c_a <= 1/%s): R_e(U0) - U0 >= %s  certified: %s" % (e, num/1000, mp.nstr(mpf(9000)/num, 5), mp.nstr(r.a - U0.b, 4), r.a > U0.b))
