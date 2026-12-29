# Referee stress tests of the elementary sub-claims of THM-S18 (L3, L4, L6, L8) and of the spanning-block argument.
import numpy as np, itertools
from fractions import Fraction as Fr
rng = np.random.default_rng(1)
zh = np.array([0, 0, 1.])
# L3: two points of the sphere |x - zhat| = 1 have x.y >= -1/2
n1 = rng.normal(size=(200000, 3)); n1 /= np.linalg.norm(n1, axis=1)[:, None]
n2 = rng.normal(size=(200000, 3)); n2 /= np.linalg.norm(n2, axis=1)[:, None]
dd = np.einsum('ij,ij->i', zh - n1, zh - n2)
print("L3 min x.y over random sphere pairs:", dd.min(), "(claim >= -1/2)")
# minimise exactly: x.y = 2|m|^2 - 2 m_z >= 2|m|(|m|-1)
from scipy.optimize import minimize
def f(v):
    a = v[:3] / np.linalg.norm(v[:3]); b = v[3:] / np.linalg.norm(v[3:]); return (zh - a) @ (zh - b)
best = min(minimize(f, rng.normal(size=6)).fun for _ in range(50)); print("   local-opt min:", best)
# L4: w = 4T(1-T)(1-u_a)(1-u_b) with tan_a tan_b = T, bound 4T(1-T)/(1+T)^2 <= 1/2
mx = -1
for T in np.linspace(1e-3, 0.999, 500):
    x = np.exp(np.linspace(-12, 12, 2001)); ua = x / (1 + x); xb = T * T / x; ub = xb / (1 + xb)
    w = 4 * T * (1 - T) * (1 - ua) * (1 - ub)
    assert w.max() <= 4 * T * (1 - T) / (1 + T) ** 2 + 1e-12
    mx = max(mx, w.max())
print("L4 max w over grid:", mx, "(claim <= 1/2)")
# check d_a.d_b = -w for opposite phases
for _ in range(1000):
    T = rng.uniform(0.01, 0.99); ta = np.exp(rng.normal()); tb = T / ta
    tha, thb = np.arctan(ta), np.arctan(tb); ph = rng.uniform(0, 2 * np.pi)
    ya = np.array([np.cos(tha), np.exp(1j * ph) * np.sin(tha)]); yb = np.array([np.cos(thb), -np.exp(1j * ph) * np.sin(thb)])
    t = (1 / (3 * T) + 1) / 4; G = np.diag([1 / 3, 4 * t - 1])
    assert abs(ya.conj() @ G @ yb) < 1e-12
    def bl(y): return np.array([2 * np.real(np.conj(y[0]) * y[1]), 2 * np.imag(np.conj(y[0]) * y[1]), abs(y[0]) ** 2 - abs(y[1]) ** 2])
    da, db = zh - bl(ya), zh - bl(yb); ua, ub = np.sin(tha) ** 2, np.sin(thb) ** 2
    assert abs(da @ db + 4 * T * (1 - T) * (1 - ua) * (1 - ub)) < 1e-12
print("L4 d.d = -w identity: OK on 1000 random G_t-orthogonal pairs")
# L6: u_a + u_b with tan_a tan_b = T' ; min = 2T'/(1+T') for T' <= 1, inf = 1 for T' >= 1
for Tp in [0.2, 1/3, 0.5, 0.9, 1.0, 1.5, 3.0]:
    x = np.exp(np.linspace(-15, 15, 300001)); s = x / (1 + x) + (Tp ** 2 / x) / (1 + Tp ** 2 / x)
    print("L6 T'=%.3f: min u_a+u_b = %.6f ; 2T'/(1+T') = %.6f" % (Tp, s.min(), 2 * Tp / (1 + Tp)))
# L6 K_{1,9}: y0 y0* + 9 y1 y1* = diag(9,1) impossible with s0>0 ; check by Bloch: n0 + 9 n1 = 8 zhat => n0 = -zhat
# L8 enumeration (own code): disjoint unions of K(p,q) (p<=q) on <= 10 vertices
pats = []
def rec(rem, minpq, cur):
    if cur: pats.append(list(cur))
    for p in range(1, 10):
        for q in range(p, 10):
            if p + q <= rem and (p, q) >= minpq:
                cur.append((p, q)); rec(rem - p - q, (p, q), cur); cur.pop()
rec(10, (0, 0), [])
vals = sorted(((Fr(17 * sum(p * q for p, q in b) + 64 * max(q for p, q in b), 81), b) for b in pats), reverse=True)
print("L8: #patterns", len(pats), "; top bounds:", [(str(v), b) for v, b in vals[:6]])
print("    patterns with bound >= 9 and |U*| >= 10:", [b for v, b in vals if v >= 9 and sum(p * q for p, q in b) >= 10])
print("    #patterns |U*|>12:", sum(1 for b in pats if sum(p*q for p,q in b) > 12), " |U*|>9:", sum(1 for b in pats if sum(p*q for p,q in b) > 9))
# Spanning block: p ff* + (10-p) f'f'* = diag(9,1) => tan tan = 1/9.  Solve budget+balance for each p numerically.
from scipy.optimize import brentq
for p in range(1, 6):
    qn = 10 - p
    # unknowns th, th' with p sin^2 th + q sin^2 th' = 1 and p sin 2th = q sin 2th' (opposite phases)
    def g(th):
        s2 = (1 - p * np.sin(th) ** 2) / qn
        if s2 < 0 or s2 > 1: return np.nan
        thp = np.arcsin(np.sqrt(s2)); return p * np.sin(2 * th) - qn * np.sin(2 * thp)
    ths = np.linspace(1e-6, np.arcsin(min(1, np.sqrt(1 / p))) - 1e-9, 20001); gv = np.array([g(x) for x in ths])
    roots = [brentq(g, ths[i], ths[i + 1]) for i in range(len(ths) - 1) if np.isfinite(gv[i]) and np.isfinite(gv[i + 1]) and gv[i] * gv[i + 1] < 0]
    out = []
    for th in roots:
        thp = np.arcsin(np.sqrt((1 - p * np.sin(th) ** 2) / qn)); out.append(np.tan(th) * np.tan(thp))
    print("    spanning K(%d,%d): budget+balance solutions tan*tan' =" % (p, qn), np.round(out, 12))
