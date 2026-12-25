# Certificate for (P2) of entry 19/20 (k = 2, theta*_X <= 0.1459).  Exact rational arithmetic + monotonicity.
# U' = u_{h''} in (1/4, 1/2).  Constraints:  (alpha) U' <= 9 theta* phi(u*), phi(u) = u/(1-u);
# (beta) u_{y''} >= u_low(rho(U')), rho(U) = 9U/(1-U), u_low(rho) = the root in (0,1/4] of g(u) = rho,
#        g(u) = (1+2u)^2/(4u(1-u)) (decreasing on (0,1/4]);  and u* < 1/4 - u_{y''}.
# So U' < Psi(U') := 9 theta* phi(1/4 - u_low(rho(U'))), Psi increasing.  On [U_k, U_{k+1}] the constraint is impossible
# if Psi(U_{k+1}) <= U_k.  u_low is bounded from BELOW rigorously by bisection on g (g(u) > rho  =>  u < u_low).
from fractions import Fraction as Fr
import sys
th = Fr(sys.argv[1]) if len(sys.argv) > 1 else Fr(1459, 10000)
def g(u): return (1 + 2*u)**2 / (4*u*(1 - u))
def ulow_lower(rho, it=60):
    # largest dyadic lo with g(lo) > rho  (then lo < u_low since g decreasing); start lo = 0+, hi = 1/4 (g(1/4) = 3 <= rho)
    lo, hi = Fr(1, 10**9), Fr(1, 4)
    assert g(lo) > rho and g(hi) <= rho
    for _ in range(it):
        mid = (lo + hi) / 2
        if g(mid) > rho: lo = mid
        else: hi = mid
    return lo
def Psi_upper(U):
    rho = 9*U/(1 - U)
    ul = ulow_lower(rho, 40)          # ul <= u_low  =>  1/4 - ul >= 1/4 - u_low  => upper bound for Psi
    ustar = Fr(1, 4) - ul
    return 9*th*ustar/(1 - ustar)
N = int(sys.argv[2]) if len(sys.argv) > 2 else 64
grid = [Fr(1, 4) + Fr(k, 4*N) for k in range(N + 1)]
worst = None; ok = True
for k in range(N):
    lo, hi = grid[k], grid[k + 1]
    p = Psi_upper(hi)
    if not p <= lo: ok = False; print("FAIL on", float(lo), float(hi), float(p))
    gap = lo - p; worst = gap if worst is None or gap < worst else worst
print("certificate (P2) for theta* = %s:" % th, "", "OK" if ok else "FAILED", " min gap U_k - Psi(U_{k+1}) =", float(worst))
print("Psi(1/2) upper bound =", float(Psi_upper(Fr(1, 2))))
