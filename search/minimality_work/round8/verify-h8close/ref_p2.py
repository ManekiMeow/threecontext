# Referee's independent exact check of K2-P2 (no bisection).
# Claim: U' in (1/4,1/2), U' < Psi(U') = 9 th phi(1/4 - u_low(rho(U'))) impossible for th <= 1/6.
# Exact test on [lo,hi]: need Psi(hi) <= lo.  Psi(hi) <= lo  <=>  1/4 - u_low(rho(hi)) <= w/(1+w), w = lo/(9 th)
#   <=> u_low(rho(hi)) >= q := 1/4 - w/(1+w);  if q <= 0 true; else (g decreasing on (0,1/4]) <=> g(q) >= rho(hi).
from fractions import Fraction as Fr
import sys, math
def g(u): return (1 + 2*u)**2 / (4*u*(1 - u))
def rho(U): return 9*U/(1 - U)
def ok_interval(lo, hi, th):
    w = lo/(9*th); q = Fr(1,4) - w/(1 + w)
    if q <= 0: return True
    assert q <= Fr(1,4)
    return g(q) >= rho(hi)
def run(th, N):
    bad = 0
    for k in range(N):
        lo = Fr(1,4) + Fr(k, 4*N); hi = Fr(1,4) + Fr(k+1, 4*N)
        if not ok_interval(lo, hi, th): bad += 1
    return bad
for th, N in [(Fr(1459,10000), 64), (Fr(1,6), 256), (Fr(1,6), 64), (Fr(1,6), 1024), (Fr(17,100), 256), (Fr(3,16), 4096)]:
    print("th =", th, "N =", N, "failing subintervals:", run(th, N))
# floating hand chain
def ulow(r): return ((r - 1) - math.sqrt(r*r - 3*r))/(2*(1 + r))
def Psi(U, th):
    us = 0.25 - ulow(rho(U)); return 9*th*us/(1 - us)
for th in [1/6, 0.1459]:
    U = 0.5; chain = []
    for i in range(10):
        U = Psi(U, th); chain.append(round(U, 5))
        if U < 0.25: break
    print("th = %.4f chain:" % th, chain)
# check the stated chain values at th = 1/6 (each evaluated at previous bound)
th = 1/6
for U in [0.5, 0.41675, 0.37661, 0.34769, 0.32001, 0.28485]:
    print("Psi(%.5f) = %.6f" % (U, Psi(U, th)))
for U in [0.5, 0.36482, 0.29516]:
    print("th=0.1459 Psi(%.5f) = %.6f" % (U, Psi(U, 0.1459)))
# fixed point search: smallest th for which U = Psi(U) has a solution in (1/4,1/2)
def has_fp(th, M=20000):
    for i in range(1, M):
        U = 0.25 + 0.25*i/M
        if Psi(U, th) >= U: return True
    return False
lo_, hi_ = 0.15, 0.25
for _ in range(40):
    mid = (lo_ + hi_)/2
    if has_fp(mid, 4000): hi_ = mid
    else: lo_ = mid
print("critical theta* (float) ~", lo_, hi_)
