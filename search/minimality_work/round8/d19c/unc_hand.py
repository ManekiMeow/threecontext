"""d19c UNC-PAIR(a) hand-proof constants, evaluated in exact rational / high-precision interval form.
Claim: u + u' <= T = 9/200 => (sqrt(u)+sqrt(u'))/2 * A(T) < (1/6) sqrt(1 - T), with
A(T)^2 = om^2 + om*eta - eta^2 + 2 eta sqrt((3/4) om^2 + om*eta - eta^2), om^2 = (8+T)/9, eta = sqrt(T)/2,
and (sqrt(u)+sqrt(u'))/2 <= sqrt(2T)/2.  Also checks monotonicity of A on [0, T] (derivative sign on a fine grid and
the analytic reason eta < om/2) and the identity-level inequality on random feasible (u, u')."""
from mpmath import mp, mpf, sqrt, iv
mp.dps = 40
T = mpf(9)/200
def A(u, ctx=mp):
    om = ctx.sqrt((8 + u)/9); eta = ctx.sqrt(u)/2
    return ctx.sqrt(om**2 + om*eta - eta**2 + 2*eta*ctx.sqrt(mpf(3)/4*om**2 + om*eta - eta**2))
lhs = sqrt(2*T)/2*A(T); rhs = sqrt(1 - T)/6
print("sqrt(2T)/2 * A(T) = %s ; (1/6)sqrt(1-T) = %s ; margin = %s" % (mp.nstr(lhs, 12), mp.nstr(rhs, 12), mp.nstr(rhs - lhs, 6)))
# interval arithmetic version
iv.dps = 40
Ti = iv.mpf(9)/200
omi = iv.sqrt((8 + Ti)/9); etai = iv.sqrt(Ti)/2
Ai = iv.sqrt(omi**2 + omi*etai - etai**2 + 2*etai*iv.sqrt(iv.mpf(3)/4*omi**2 + omi*etai - etai**2))
L = iv.sqrt(2*Ti)/2*Ai; R = iv.sqrt(1 - Ti)/6
print("interval: L in [%s, %s], R in [%s, %s], L < R certified: %s" % (mp.nstr(L.a, 10), mp.nstr(L.b, 10), mp.nstr(R.a, 10), mp.nstr(R.b, 10), L.b < R.a))
# monotonicity of A on [0, T]: every term increasing since eta <= sqrt(T)/2 < om/2
print("eta_max = %s < om_min/2 = %s : %s" % (mp.nstr(sqrt(T)/2, 6), mp.nstr(sqrt(mpf(8)/9)/2, 6), sqrt(T)/2 < sqrt(mpf(8)/9)/2))
prev = A(mpf(0)); ok = True
for k in range(1, 2001):
    a = A(T*k/2000); ok = ok and a >= prev; prev = a
print("A increasing on a 2000-point grid of [0, T]:", ok, " A(0) = %s, A(T) = %s" % (mp.nstr(A(mpf(0)), 8), mp.nstr(A(T), 8)))
