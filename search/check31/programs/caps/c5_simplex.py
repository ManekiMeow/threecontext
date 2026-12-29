"""C5: 38 r + 33 q + (128/25) sum C(h_z,2) p_z <= 16 for an event c with exactly three neighbours S in one context.
(a) the constants of the square for (x,y,lam) = (1,1,5/4), k = 3, in fractions;
(b) the expansion of the square, coefficient by coefficient, with symbolic unknown inner products (all 7x7 mask patterns);
(c) numerical control of 1 - RHS = |V|^2 on random complex data (own data: random Hermitian products that satisfy the state equations)."""
from fractions import Fraction as Q
from itertools import product
k, x, y, lam = 3, Q(1), Q(1), Q(5, 4)
s = Q(1)                      # y/sqrt(x)
a = {"B": Q(1), "C": Q(2)}    # sqrt(x), (k-1)/sqrt(x)
g = {D: 2 * (1 + s * a[D]) / (1 + a[D] ** 2) for D in "BC"}
u = {h: Q(k - h, h * (k - 1)) for h in (1, 2, 3)}
b = {(D, h): g[D] / (1 + s * a[D] * u[h]) for D in "BC" for h in (1, 2, 3)}
P = {(D, h): 2 * b[D, h] - b[D, h] ** 2 * (1 + a[D] ** 2 * u[h]) for D in "BC" for h in (1, 2, 3)}
cr = 2 * lam * (g["B"] + g["C"] - 1) - (1 + s * s) * lam ** 2
cq = (1 + lam) ** 2 - 2 * lam * g["C"]
print("g", g, "coefficient of r", cr, "of q", cq, "P", {k: str(v) for k, v in P.items()})
assert cr == Q(38, 16) and cq == Q(33, 16)
assert all(P["B", h] == 0 for h in (1, 2, 3)) and [P["C", h] for h in (1, 2, 3)] == [0, Q(8, 25), Q(24, 25)]
# (b) simplex vectors: Gram of w_i is (1, -1/2)
W = [[Q(1) if i == j else Q(-1, 2) for j in range(3)] for i in range(3)]
def T(m): return [i for i in range(3) if m >> i & 1]
def dotY(i, D, m):       # Y_i . v_z
    t = T(m); return b[D, len(t)] * (1 + s * a[D] * sum(W[i][j] for j in t) / len(t))
def dotv(D, m, E, n):    # v_z . v_z'
    t, r = T(m), T(n)
    return b[D, len(t)] * b[E, len(r)] * (1 + a[D] * a[E] * sum(W[i][j] for i in t for j in r) / (len(t) * len(r)))
for D in "BC":
    for m in range(1, 8):
        assert all(dotY(i, D, m) == g[D] for i in T(m))
        h = len(T(m)); assert 2 * b[D, h] - dotv(D, m, D, m) == P[D, h]
for m, n in product(range(1, 8), repeat=2):
    if not m & n:
        assert dotv("B", m, "C", n) == 0
print("mask identities: all 7 x 7 patterns ok")
# (c) numeric control with formal Hermitian data
import random, cmath
random.seed(5)
worst = 0
for trial in range(200):
    # B side: cells by mask; C side: c and cells by mask.  unknown products <f_i|f_z> for i in T_z, free subject to the sums
    mb = [random.randrange(0, 8) for _ in range(random.randint(3, 9))] + [7]
    mc = [random.randrange(0, 8) for _ in range(random.randint(3, 9))] + [7]
    z = lambda: complex(random.uniform(-1, 1), random.uniform(-1, 1))
    fic = [z() for _ in range(3)]                    # <f_i|f_c>
    fb = [[z() if m >> i & 1 else 0 for m in mb] for i in range(3)]
    fc = [[z() if m >> i & 1 else 0 for m in mc] for i in range(3)]
    p = [random.uniform(.01, .11) for _ in range(3)]
    q = random.uniform(.01, .11)
    for i in range(3):                               # state equations: sums = p_i, and sum_i <f_c|f_i> = q
        pass
    d = (q - sum(fic)) / 3
    fic = [v + d for v in fic]
    for i in range(3):
        fb[i][-1] += p[i] - sum(fb[i]); fc[i][-1] += p[i] - fic[i] - sum(fc[i])
    pb = [random.uniform(.01, .11) for _ in mb]; pc = [random.uniform(.01, .11) for _ in mc]
    bc = {(j, l): (z() if not mb[j] & mc[l] else 0) for j in range(len(mb)) for l in range(len(mc))}
    # |V|^2 computed term by term from V = e(psi-(1+l)f_c) + l sum Y_i f_i - sum v_z f_z
    L = float(lam)
    val = 1 - 2 * (1 + L) * q + (1 + L) ** 2 * q + L * L * 2 * sum(p) + 2 * L * (sum(p) - (1 + L) * sum(v.real for v in fic))
    for M, pz, F, D in ((mb, pb, fb, "B"), (mc, pc, fc, "C")):
        for j, m in enumerate(M):
            if not m: continue
            h = len(T(m))
            val += float(dotv(D, m, D, m)) * pz[j] - 2 * float(b[D, h]) * pz[j]
            val -= 2 * L * sum(float(dotY(i, D, m)) * F[i][j].real for i in range(3) if F[i][j] != 0)
    for (j, l), v in bc.items():
        if v and mb[j] and mc[l]:
            val += 2 * float(dotv("B", mb[j], "C", mc[l])) * v.real
    rhs = float(cr) * sum(p) + float(cq) * q + sum(float(P["C", len(T(m))]) * pc[l] for l, m in enumerate(mc) if m)
    worst = max(worst, abs(val - (1 - rhs)))
print("formal numeric control, largest deviation", worst)
print("row: 16*250 =", 16 * 250, " 38*25 =", 38 * 25, " 33*25 =", 33 * 25, " (128/25)*25 =", Q(128, 25) * 25)
