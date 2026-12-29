r"""round9/h8k: synthetic check of K1-DREQ (k = 1): for a in A_0 with d = |N_X(a) cap X_0| in {1, 2} and
sum_{x in N_X(a) cap X_0} c_x (3 + conj(r_a) f_x) = 3/4 (K1-SPLIT), c_x in (0, 1/9], |phi_x|^2 <= u_x = 1 - 9 c_x
(3.101(a)), f_x = phi_x/s_x:  rho_a = |r_a|^2 >= 45/4 (d = 1) and >= 9/16 (d = 2); both constants attained."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
rng = np.random.default_rng(91)
W = {}
def rec(k, v):
    v = float(v); o = W.get(k, (-np.inf, 0)); W[k] = (max(o[0], v), o[1] + 1)
def rho_needed(c, phi):
    s = np.sqrt(c); f = phi / s; m = c.sum()
    rb = (0.75 - 3 * m) / (c * f).sum()     # conj(r_a)
    assert abs((c * (3 + rb * f)).sum() - 0.75) < 1e-9
    return abs(rb) ** 2
for d, bound in ((1, 45 / 4), (2, 9 / 16)):
    best = np.inf
    for trial in range(200000):
        c = rng.uniform(0, 1 / 9, d)
        if trial % 3 == 0: c = 1 / 9 - rng.exponential(0.01, d); c = np.clip(c, 1e-6, 1 / 9)
        u = 1 - 9 * c
        mod = np.sqrt(u * rng.uniform(0, 1, d) ** 0.2); ph = np.exp(2j * np.pi * rng.uniform(size=d))
        if trial % 2 == 0: ph = np.ones(d) * np.exp(2j * np.pi * rng.uniform())   # aligned phases
        rho = rho_needed(c, mod * ph); best = min(best, rho)
        rec("K1-DREQ d=%d: %.4f - rho (<= 0)" % (d, bound), bound - rho)
    print("d=%d: smallest rho found %.6f (bound %.6f)" % (d, best, bound))
# extremal cases
rec("K1-DREQ d=1 extremal c=1/14, |phi|^2 = u: |rho - 45/4|", abs(rho_needed(np.array([1 / 14]), np.array([np.sqrt(5 / 14)])) - 45 / 4))
rec("K1-DREQ d=2 extremal c=(1/10,1/10), |phi|^2 = u: |rho - 9/16|", abs(rho_needed(np.array([.1, .1]), np.sqrt(np.array([.1, .1]))) - 9 / 16))
# K1-TWIN: one X_1-neighbour x: c_x(3 + conj(r_a) f_x) = 1/4 forces conj(r_a) f_x = 1/(4 c_x) - 3 (real)
for trial in range(1000):
    c = rng.uniform(1e-3, 1 / 9); phi = np.sqrt(1 - 9 * c) * rng.uniform() * np.exp(2j * np.pi * rng.uniform()); f = phi / np.sqrt(c)
    rb = (0.25 / c - 3) / f
    rec("K1-TWIN: c(3 + conj(r) f) - 1/4", abs(c * (3 + rb * f) - 0.25))
    rec("K1-TWIN: Im(conj(r) f)", abs((rb * f).imag))
for k, v in W.items(): print("  %-72s max %.2e (%d)" % (k, v[0], v[1]))
