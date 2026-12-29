"""Own exact check (Sturm sequences, Fractions) of every one-variable bound used for the
two trace inequalities, the cap F < 41/20 and Q <= 22 at sizes (10,10,11).
Nothing is imported from the audited code; the two polynomials are typed in and compared
with the source text at the end."""
from fractions import Fraction as Q
import re, sys

def trim(p):
    p = list(p)
    while p and p[-1] == 0: p.pop()
    return p
def add(p, q, c=1):
    n = max(len(p), len(q)); return trim([(p[i] if i < len(p) else 0) + c*(q[i] if i < len(q) else 0) for i in range(n)])
def mul(p, q):
    r = [Q(0)]*(len(p)+len(q)-1) if p and q else []
    for i, a in enumerate(p):
        for j, b in enumerate(q): r[i+j] += a*b
    return trim(r)
def divmod_(p, q):
    p = [Q(x) for x in p]; q = trim(q); out = [Q(0)]*max(0, len(p)-len(q)+1)
    while len(trim(p)) >= len(q):
        p = trim(p); k = len(p)-len(q); c = p[-1]/q[-1]; out[k] = c
        p = add(p, [Q(0)]*k + [c*x for x in q], -1)
        if not p: break
    return trim(out), trim(p)
def gcd(p, q):
    p, q = trim(p), trim(q)
    while q: p, q = q, divmod_(p, q)[1]
    return [x/p[-1] for x in p]
def der(p): return trim([i*c for i, c in enumerate(p)][1:])
def val(p, x):
    r = Q(0)
    for c in reversed(p): r = r*x + c
    return r
def squarefree(p):
    """Yun: list of (factor, multiplicity)."""
    p = [Q(x) for x in trim(p)]; out = []; c = gcd(p, der(p)); w = divmod_(p, c)[0]; i = 1
    while len(w) > 1:
        y = gcd(w, c); f = divmod_(w, y)[0]
        if len(f) > 1: out.append((f, i))
        w = y; c = divmod_(c, y)[0]; i += 1
    return out
def sturm(p, a, b):
    """distinct roots of squarefree p in the open interval (a,b), endpoints allowed to be roots"""
    n = 0
    for x in (a, b):
        while val(p, x) == 0: p = divmod_(p, [-x, Q(1)])[0]
    if len(p) <= 1: return 0
    seq = [p, der(p)]
    while len(seq[-1]) > 1:
        r = divmod_(seq[-2], seq[-1])[1]
        if not r: break
        seq.append([-x for x in r])
    def var(x):
        s = [v for v in (val(q, x) for q in seq) if v != 0]
        return sum(1 for u, v in zip(s, s[1:]) if u*v < 0)
    return var(a) - var(b)
def nonneg(p, a, b):
    """exact test of p >= 0 on [a,b]"""
    p = [Q(x) for x in trim(p)]; a, b = Q(a), Q(b)
    if not p: return True
    odd = [f for f, m in squarefree(p) if m % 2]
    if any(sturm(f, a, b) for f in odd): return False
    # one interior point which is not a root
    k = 2
    while True:
        for i in range(1, k):
            x = a + (b-a)*Q(i, k)
            v = val(p, x)
            if v != 0: return v > 0 and val(p, a) >= 0 and val(p, b) >= 0
        k += 1

P = [0, 53, 0, -170, -43, 151, 50]
R = [0, 29, 0, -100, -1, 84, 25]
def L(poly, a, b):
    """(3+z)(a + b z^2 - poly(z))"""
    return mul([Q(3), Q(1)], add([Q(a), Q(0), Q(b)], poly, -1))
checks = 0
def test(name, p, lo, hi, const, slope=0):
    global checks
    checks += 1
    ok = nonneg(add(p, [Q(const), Q(slope)], -1), lo, hi)
    print(("ok   " if ok else "FAIL ")+name)
    return ok
T, E = Q(27, 10), Q(11, 10)
good = True
A = L(P, 122, 57); H = L(P, 159, 1500)
good &= test("P: L>=364 on [-2,1.1]", A, -2, E, 364)
good &= test("P: L>=412 on [-2.7,-1]", A, -T, -1, 412)
good &= test("P: L>=-1/5 on [-3,-1]", A, -3, -1, Q(-1, 5))
good &= test("P: H>=477 on [-2,1.1]", H, -2, E, 477)
good &= test("P: H>=11914z-5442 on [0,1.1]", H, 0, E, -5442, 11914)
good &= test("P: H>=-5442 on [-2,0]", H, -2, 0, -5442)
good &= test("P: H>=11914(3+z) on [-3,-2.7]", H, -3, -T, 3*11914, 11914)
good &= test("P: H>=3372 on [-2,-1]", H, -2, -1, 3372)
low = 2*(122*28 + 57*4) - (18*364 + 412 - Q(9, 5))
print("first polynomial x<=2.7: twice trace <=", low, "< 328", low < 328); good &= low < 328
top = 2*(159*28 + 1500*4) - (16*477 - 2*5442 + 2*11914)
print("first polynomial x>=2.7: twice trace <=", top, "= 328", top == 328); good &= top == 328
A = L(R, 40, 31); B = L(R, 87, 76); C = L(R, 87, 900)
good &= test("R: (40,31)>=115.5 on [-2,1]", A, -2, 1, Q(231, 2))
good &= test("R: (40,31)>=120 on [-2.7,-1]", A, -T, -1, 120)
good &= test("R: (40,31)>=-1/20 on [-3,-1]", A, -3, -1, Q(-1, 20))
good &= test("R: (87,76)>=261 on [-2,1.1]", B, -2, E, 261)
good &= test("R: (87,76)+28z>=1299/5 on [-2,0]", B, -2, 0, Q(1299, 5), -28)
good &= test("R: (87,76)+28z>=449 on [1,1.1]", B, 1, E, 449, -28)
good &= test("R: (87,76)+28z>=275.9 on [-2.7,-1]", B, -T, -1, Q(2759, 10), -28)
good &= test("R: (87,76)>=0 on [-3,-1]", B, -3, -1, 0)
good &= test("R: (87,900)>=261 on [-2,1.1]", C, -2, E, 261)
good &= test("R: (87,900)>=6970z-3170 on [0,1.1]", C, 0, E, -3170, 6970)
good &= test("R: (87,900)>=6970(3+z) on [-3,-2.7]", C, -3, -T, 3*6970, 6970)
good &= test("R: (87,900)>=1952 on [-2,-1]", C, -2, -1, 1952)
v1 = 2*(40*28+31*4) - (18*Q(231, 2) + 120 - Q(9, 20)); print("second, case 1:", v1, v1 < 296); good &= v1 < 296
v2 = 2*(87*28+76*4) - (14*261 + 3*Q(1299, 5) + 449 + Q(2759, 10) + 28); print("second, case 2:", v2, v2 < 296); good &= v2 < 296
v3 = 2*(87*28+900*4) - (16*261 - 2*3170 + 2*6970); print("second, case 3:", v3, v3 == 296); good &= v3 == 296
# scalar steps of F<41/20 and Q<=22
f = [Q(0), Q(0), Q(3), Q(-1)]; g = [Q(0), Q(0), Q(3), Q(1)]
def shift(p, c):  # p(x+c)
    r = []
    for a in reversed(p): r = add(mul(r, [Q(c), Q(1)]), [Q(a)])
    return r
a = Q(11, 10)
print("g(a)+2+3f(a/3)-8 =", val(g, a)+2+3*val(f, a/3)-8)
good &= val(g, a)+2+3*val(f, a/3) > 8
p = add(add(f, shift(g, -1-a)), [val(g, a)-8])
good &= test("f(x)+g(a)+g(x-1-a)-8>0 on [2.1,3]", p, Q(21, 10), 3, Q(1, 100))
good &= test("f(x)+g(a)-8>0 on [2,2.1]", add(f, [val(g, a)-8]), 2, Q(21, 10), Q(1, 100))
good &= test("x^2>=g'(x-1-a) on [2.1,3]", add([Q(0), Q(0), Q(1)], shift(der(g), -1-a), -1), Q(21, 10), 3, 0)
j = [Q(0), Q(0), Q(1), Q(1, 4)]; h = [Q(0), Q(0), Q(3, 2), Q(1, 4)]
# w-Delta <= 8 + x^2(x-2) - j(x-1) <= 11 on [2,3]
good &= test("Q: 8+x^2(x-2)-j(x-1)<=11 on [2,3]", add([Q(3), Q(0), Q(2), Q(-1)], shift(j, -1)), 2, 3, 0)
good &= test("Q: x^2>=h'(x-1) on [2,3]", add([Q(0), Q(0), Q(1)], shift(der(h), -1), -1), 2, 3, 0)
good &= test("Q: x^2>=j'(x-1) on [2,3]", add([Q(0), Q(0), Q(1)], shift(der(j), -1), -1), 2, 3, 0)
# Q_UPPER linear inequality: 17/12(13s^2-4s+1) >= 1-s^2, 9s^2 <= 13s^2-4s+1 needed corner
good &= test("233s^2-68s+5>0", [5, -68, 233], 0, 1, Q(1, 100))
good &= test("corner: (2s-1)^2>=13s^2-4s+1-9s^2 (equality)", add(add(mul([-1, 2], [-1, 2]), [1, -4, 13], -1), [0, 0, 9]), 0, 1, 0)
print("one-variable tests", checks, "all ok" if good else "PROBLEM")
src = open('../../../../unequal/joint_spectral.py').read()
src2 = open('../../../../unequal/joint_frame.py').read()
print("polynomials agree with source:", eval(re.search(r'FRAME_POLYNOMIAL = (\(.*?\))', src).group(1)) == tuple(P), eval(re.search(r'POLYNOMIAL = (\(.*?\))', src2).group(1)) == tuple(R))
